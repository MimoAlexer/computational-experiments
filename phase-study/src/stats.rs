//! An observation is a whole randomized scene and its samples.
//! For pooled analyses average inside a shared trial first.
use crate::model::{Stage, SHIFTS};
use crate::rng::{block, Stream};

pub const Z: f64 = 1.95996398454;
pub const BOOT: usize = 4000;

#[derive(Debug, Clone, Copy, Default)]
pub struct Moments {
    pub e: f64,
    pub sq: f64,
}
impl Moments {
    pub fn of(e: f64) -> Self {
        Self { e, sq: e * e }
    }
    pub fn add(&mut self, other: Self) {
        self.e += other.e;
        self.sq += other.sq;
    }
    pub fn divide(&mut self, count: usize) {
        self.e /= count as f64;
        self.sq /= count as f64;
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Interval {
    pub est: f64,
    pub lo: f64,
    pub hi: f64,
}
impl Interval {
    fn sqrt(self) -> Self {
        Self {
            est: self.est.sqrt(),
            lo: self.lo.max(0.0).sqrt(),
            hi: self.hi.sqrt(),
        }
    }
}

pub fn mean_interval(v: impl Iterator<Item = f64>) -> Interval {
    let mut mean = 0.0;
    let mut ss = 0.0;
    let mut k = 0usize;
    for x in v {
        k += 1;
        let d = x - mean;
        mean += d / k as f64;
        ss += d * (x - mean);
    }
    assert!(k >= 2);
    let half = Z * (ss.max(0.0) / (k * (k - 1)) as f64).sqrt();
    Interval {
        est: mean,
        lo: mean - half,
        hi: mean + half,
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Summary {
    pub bias: Interval,
    pub rmse: Interval,
}
impl Summary {
    pub fn new(v: &[Moments]) -> Self {
        Self {
            bias: mean_interval(v.iter().map(|m| m.e)),
            rmse: mean_interval(v.iter().map(|m| m.sq)).sqrt(),
        }
    }
    pub fn fields(self) -> String {
        let (b, r) = (self.bias, self.rmse);
        format!(
            "{:.17},{:.17},{:.17},{:.17},{:.17},{:.17}",
            b.est, b.lo, b.hi, r.est, r.lo, r.hi
        )
    }
}

pub struct Tails {
    pub mae: f64,
    pub p95: f64,
    pub rate: f64,
    pub worst: usize,
}
pub fn tails(errors: &[Moments]) -> Tails {
    assert!(!errors.is_empty());
    let mut abs = Vec::with_capacity(errors.len());
    let mut worst = 0;
    let mut hits = 0;
    for (j, err) in errors.iter().enumerate() {
        let a = err.e.abs();
        abs.push(a);
        if a > errors[worst].e.abs() {
            worst = j;
        }
        // An exactly 0.10 difference can round to 0.09999999999999998.
        if a >= 0.10 - 1e-14 {
            hits += 1;
        }
    }
    let len = abs.len();
    let mae = abs.iter().sum::<f64>() / len as f64;
    abs.sort_unstable_by(f64::total_cmp);
    Tails {
        mae,
        p95: abs[(95 * len).div_ceil(100) - 1],
        rate: hits as f64 / len as f64,
        worst,
    }
}

/// Paired percentile intervals, with an identical set of 4,000 resamples
/// for all three method differences. Resample trial IDs, never individual
/// case rows or point classifications. Use nearest-rank quantiles.
pub fn bootstrap(stage: Stage, seed: u64, pooled: &[Vec<Moments>; 3]) -> [Interval; 3] {
    assert!(pooled.iter().all(|v| v.len() == SHIFTS) && SHIFTS.is_power_of_two());
    let pairs = [(0, 1), (0, 2), (2, 1)];
    let mut deltas: [Vec<f64>; 3] = std::array::from_fn(|_| Vec::with_capacity(BOOT));
    for k in 0..BOOT {
        let mut r = Stream::new(seed, block(stage as u8, 0, 100, 7, k));
        let mut sum = [0.0_f64; 3];
        for _ in 0..SHIFTS {
            let j = (r.word() >> (64 - SHIFTS.trailing_zeros())) as usize;
            for i in 0..3 {
                sum[i] += pooled[i][j].sq;
            }
        }
        let rms = sum.map(|x| (x / SHIFTS as f64).sqrt());
        for (d, (a, b)) in pairs.iter().enumerate() {
            deltas[d].push(rms[*a] - rms[*b]);
        }
    }
    let obs = pooled.each_ref().map(|v| Summary::new(v).rmse.est);
    std::array::from_fn(|k| {
        deltas[k].sort_unstable_by(f64::total_cmp);
        let (a, b) = pairs[k];
        Interval {
            est: obs[a] - obs[b],
            lo: deltas[k][BOOT / 40 - 1],
            hi: deltas[k][39 * BOOT / 40 - 1],
        }
    })
}
