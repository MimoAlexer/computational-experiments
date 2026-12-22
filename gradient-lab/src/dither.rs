//! Coordinate-based stochastic rounding and two finite ranked threshold arrays.
pub const TILE: usize = 64;
const AREA: usize = TILE * TILE;
pub const MASK_COUNT: usize = 4;
pub const MASK_KEY: u64 = 0x4d41534b5f363421;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Nearest,
    White,
    Bayer,
    Blue,
}
pub const METHODS: [Method; 4] = [Method::Nearest, Method::White, Method::Bayer, Method::Blue];
impl Method {
    pub fn name(self) -> &'static str {
        match self {
            Self::Nearest => "nearest",
            Self::White => "white",
            Self::Bayer => "bayer",
            Self::Blue => "blue",
        }
    }
}
/// SplitMix64 output scrambler, including the initial Weyl increment.
/// Here the argument is a key xor a counter, so pixels can be visited in any order.
pub fn mix(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}
pub fn uniform(x: u64) -> f64 {
    ((mix(x) >> 32) as f64 + 0.5) / 4294967296.0
}
pub fn white(key: u64, x: usize, y: usize) -> f64 {
    uniform(key ^ ((y as u64) << 32) ^ x as u64)
}

/// A shuffled permutation by sorting distinct scrambled keys. No modulo sampling.
pub fn shuffled(key: u64) -> Vec<usize> {
    let mut p: Vec<_> = (0..AREA).collect();
    p.sort_unstable_by_key(|&i| mix(key ^ i as u64));
    p
}
/// Base [[0,2],[3,1]]. At each expansion copy 4B + quadrant offset.
pub fn bayer(mut x: usize, mut y: usize) -> usize {
    let mut rank = 0;
    for _ in 0..3 {
        rank = 4 * rank + [[0, 2], [3, 1]][y & 1][x & 1];
        x >>= 1;
        y >>= 1;
    }
    rank
}

#[derive(Clone)]
struct Field {
    active: Vec<bool>,
    density: Vec<i64>,
    kernel: Vec<i64>,
}
impl Field {
    fn new() -> Self {
        // Integer weights make updates path independent and tie handling reproducible.
        let kernel = (0..AREA)
            .map(|i| {
                let x = i % TILE;
                let y = i / TILE;
                let d2 = x.min(TILE - x).pow(2) + y.min(TILE - y).pow(2);
                (1e12 * (-(d2 as f64) / 4.5).exp()).round() as i64
            })
            .collect();
        Self {
            active: vec![false; AREA],
            density: vec![0; AREA],
            kernel,
        }
    }
    fn toggle(&mut self, i: usize) {
        self.active[i] = !self.active[i];
        let sign = if self.active[i] { 1 } else { -1 };
        for (j, d) in self.density.iter_mut().enumerate() {
            let dx = (j % TILE + TILE - i % TILE) % TILE;
            let dy = (j / TILE + TILE - i / TILE) % TILE;
            *d += sign * self.kernel[dy * TILE + dx];
        }
    }
    // All ties use the earliest row-major index.
    fn cluster(&self) -> usize {
        (0..AREA)
            .filter(|&j| self.active[j])
            .min_by_key(|&j| -self.density[j])
            .unwrap()
    }
    fn void(&self) -> usize {
        (0..AREA)
            .filter(|&j| !self.active[j])
            .min_by_key(|&j| self.density[j])
            .unwrap()
    }
    fn invert(&mut self) {
        let total: i64 = self.kernel.iter().sum();
        for i in 0..AREA {
            self.active[i] = !self.active[i];
            self.density[i] = total - self.density[i];
        }
    }
}
pub struct Mask {
    pub ranks: Vec<usize>,
    pub swaps: usize,
    pub key: u64,
}
impl Mask {
    /// Ulichney's three-phase void-and-cluster construction, with a fixed-point
    /// toroidal Gaussian and a strict-improvement relaxation stopping rule.
    pub fn build(index: usize) -> Self {
        let key = mix(MASK_KEY ^ index as u64);
        const START: usize = 410;
        let mut field = Field::new();
        for &j in &shuffled(key)[..START] {
            field.toggle(j)
        }
        let mut swaps = 0;
        loop {
            let a = field.cluster();
            field.toggle(a);
            let b = field.void();
            if field.density[b] >= field.density[a] {
                field.toggle(a);
                break;
            }
            field.toggle(b);
            swaps += 1;
            assert!(swaps < 100000, "no convergence");
        }
        let mut ranks = vec![usize::MAX; AREA];
        let mut sparse = field.clone();
        for rank in (0..START).rev() {
            let a = sparse.cluster();
            sparse.toggle(a);
            ranks[a] = rank;
        }
        for rank in START..AREA / 2 {
            let b = field.void();
            field.toggle(b);
            ranks[b] = rank;
        }
        field.invert();
        for rank in AREA / 2..AREA {
            let a = field.cluster();
            field.toggle(a);
            ranks[a] = rank;
        }
        let mut check = ranks.clone();
        check.sort_unstable();
        assert!(check.into_iter().eq(0..AREA));
        Self { ranks, swaps, key }
    }
}
#[inline]
pub fn threshold(method: Method, key: u64, mask: &Mask, x: usize, y: usize) -> f64 {
    match method {
        Method::Nearest => 0.5,
        Method::White => white(key, x, y),
        Method::Bayer => (bayer(x, y) as f64 + 0.5) / 64.0,
        Method::Blue => (mask.ranks[(y % TILE) * TILE + x % TILE] as f64 + 0.5) / (AREA as f64),
    }
}
#[inline]
pub fn quantize(code: f64, t: f64) -> u8 {
    debug_assert!((0.0..=255.0).contains(&code) && t > 0.0 && t < 1.0);
    let floor = code.floor();
    (floor + (code - floor >= t) as u8 as f64) as u8
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn endpoints_half_and_threshold() {
        for t in [1.0 / 8192.0, 0.5, 8191.0 / 8192.0] {
            assert_eq!(quantize(0.0, t), 0);
            assert_eq!(quantize(255.0, t), 255);
        }
        assert_eq!(quantize(4.5, 0.5), 5);
        assert_eq!(quantize(4.499, 0.5), 4);
        assert_eq!(quantize(99.25, 0.25), 100);
        assert_eq!(quantize(99.25, 0.251), 99);
    }
    #[test]
    fn bayer_reference_and_permutation() {
        assert_eq!(
            (0..8).map(|x| bayer(x, 0)).collect::<Vec<_>>(),
            [0, 32, 8, 40, 2, 34, 10, 42]
        );
        assert_eq!(
            (0..8).map(|x| bayer(x, 1)).collect::<Vec<_>>(),
            [48, 16, 56, 24, 50, 18, 58, 26]
        );
        let mut b: Vec<_> = (0..64).map(|i| bayer(i % 8, i / 8)).collect();
        b.sort();
        assert!(b.into_iter().eq(0..64));
    }
    #[test]
    fn hash_vector() {
        assert_eq!(mix(0), 0xe220a8397b1dcdaf);
    }
    #[test]
    fn toroidal_distance_and_reverse() {
        let mut f = Field::new();
        f.toggle(0);
        assert_eq!(f.density[1], f.density[TILE - 1]);
        assert_eq!(f.density[1], f.density[(TILE - 1) * TILE]);
        let old = f.density.clone();
        f.invert();
        f.invert();
        assert_eq!(old, f.density);
        f.toggle(0);
        assert!(f.density.iter().all(|&v| v == 0));
    }
    #[test]
    fn ranked_coverage() {
        let m = Mask::build(0);
        assert!(m.swaps > 0);
        for (method, n) in [(Method::Bayer, 8), (Method::Blue, 64)] {
            for k in 0..=8 {
                let count = (0..n * n)
                    .filter(|&i| {
                        quantize(
                            20.0 + k as f64 / 8.0,
                            threshold(method, 0, &m, i % n, i / n),
                        ) == 21
                    })
                    .count();
                assert_eq!(count, n * n * k / 8);
            }
        }
    }
}
