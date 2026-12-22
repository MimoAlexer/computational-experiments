//! Public-domain xoshiro256++ transition, seeded by four SplitMix64 outputs.
//! This PRNG is for simulation. Seed addressing isolates methods and panels.
pub const MASTER: u64 = 0x4d415a455f323631;
fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}
pub fn seed(stage: usize, grid: usize, panel: usize, block: usize, tag: usize) -> u64 {
    assert!(stage < 256 && grid < 256 && panel < 256 && block <= u32::MAX as usize && tag < 256);
    mix(MASTER
        ^ ((stage as u64) << 56)
        ^ ((grid as u64) << 48)
        ^ ((panel as u64) << 40)
        ^ ((block as u64) << 8)
        ^ tag as u64)
}
pub struct Rng([u64; 4]);
impl Rng {
    pub fn new(mut key: u64) -> Self {
        Self(std::array::from_fn(|_| {
            key = key.wrapping_add(0x9e3779b97f4a7c15);
            mix(key)
        }))
    }
    pub fn next(&mut self) -> u64 {
        let s = &mut self.0;
        let result = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }
    pub fn below(&mut self, bound: usize) -> usize {
        assert!(bound > 0);
        let b = bound as u64;
        // Discard the incomplete residue cycle at the low end of 0..2^64.
        let cutoff = b.wrapping_neg() % b;
        loop {
            let x = self.next();
            if x >= cutoff {
                return (x % b) as usize;
            }
        }
    }
    pub fn pair(&mut self, n: usize) -> (usize, usize) {
        let a = self.below(n);
        let b = self.below(n - 1);
        (a, b + usize::from(b >= a))
    }
}
