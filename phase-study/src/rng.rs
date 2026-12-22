//! Disjoint counter blocks with the SplitMix64 output permutation.
//! This is a deterministic simulation generator. It is not for cryptography.
pub const DEFAULT_SEED: u64 = 0x51a7_0ace_5eed_2026;
const GOLDEN: u64 = 0x9e37_79b9_7f4a_7c15;

#[derive(Clone, Copy)]
pub struct Stream {
    state: u64,
    used: u32,
}

/// High-to-low bytes: stage, case index, n, purpose, trial (2), draw (2).
/// Case 0 is reserved for shared scene draws or family resampling.
/// One block holds 65,536 draws. Even the largest point stream needs only 20,000.
pub fn block(stage: u8, case_id: u8, n: usize, purpose: u8, trial: usize) -> u64 {
    assert!(n <= 255 && trial < 65536);
    ((stage as u64) << 56)
        | ((case_id as u64) << 48)
        | ((n as u64) << 40)
        | ((purpose as u64) << 32)
        | ((trial as u64) << 16)
}
pub fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

impl Stream {
    pub fn new(seed: u64, counter: u64) -> Self {
        assert_eq!(counter & 65535, 0);
        Self {
            state: seed.wrapping_add(counter.wrapping_mul(GOLDEN)),
            used: 0,
        }
    }

    #[inline(always)]
    pub fn word(&mut self) -> u64 {
        assert!(self.used < 65536);
        self.used += 1;
        let z = mix(self.state);
        self.state = self.state.wrapping_add(GOLDEN);
        z
    }

    /// Midpoints of 2^44 bins. Enough headroom to keep (i+u)/n inside cell i
    /// after binary64 rounding for all n here, including the last cell.
    #[inline(always)]
    pub fn unit(&mut self) -> f64 {
        ((self.word() >> 20) as f64 + 0.5) * (1.0 / 17_592_186_044_416.0)
    }
}
