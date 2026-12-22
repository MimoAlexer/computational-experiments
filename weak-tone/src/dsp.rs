//! Real time records. The target is exactly one quarter of the sampling rate.
use std::f64::consts::TAU;

pub const FS: f64 = 4096.;
pub const TARGET: f64 = FS / 4.;
pub const GAP: f64 = 32. / 3.;
pub const WEAK: f64 = 0.020;
pub const SIGMA: f64 = 0.10;
pub const LENGTHS: [usize; 3] = [512, 1024, 2048];
pub const MAX_N: usize = 2048;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Window {
    Rectangular,
    Hann,
    Blackman,
}
pub const WINDOWS: [Window; 3] = [Window::Rectangular, Window::Hann, Window::Blackman];

impl Window {
    pub fn name(self) -> &'static str {
        match self {
            Self::Rectangular => "rectangular",
            Self::Hann => "hann",
            Self::Blackman => "blackman",
        }
    }

    pub fn weights(self, n: usize) -> Vec<f64> {
        (0..n)
            .map(|j| {
                let u = TAU * j as f64 / n as f64;
                match self {
                    Self::Rectangular => 1.,
                    Self::Hann => 0.5 - 0.5 * u.cos(),
                    Self::Blackman => 0.42 - 0.50 * u.cos() + 0.08 * (2.0 * u).cos(),
                }
            })
            .collect()
    }
}

#[derive(Clone, Copy, Default)]
pub struct Phasor(pub f64, pub f64);

impl Phasor {
    pub fn magnitude(self) -> f64 {
        self.0.hypot(self.1)
    }
    pub fn scale(self, a: f64) -> Self {
        Self(self.0 * a, self.1 * a)
    }
}

impl std::ops::Add for Phasor {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self(self.0 + other.0, self.1 + other.1)
    }
}

/// Unnormalised exact target-bin quadratures [1,-i,-1,i,...], in groups of four.
fn bin(w: &[f64], x: &[f64]) -> Phasor {
    assert!(x.len() >= w.len() && w.len() % 4 == 0);
    let mut z = Phasor::default();
    for (a, b) in w.chunks_exact(4).zip(x.chunks_exact(4)) {
        z.0 += a[0] * b[0] - a[2] * b[2];
        z.1 += a[3] * b[3] - a[1] * b[1];
    }
    z
}

/// A single window and record length. Input x may be a longer shared trial.
pub struct Detector {
    pub n: usize,
    pub window: Window,
    pub weights: Vec<f64>,
    pub gain: f64,
    pub enbw: f64,
    norm: f64,
}
impl Detector {
    pub fn new(n: usize, window: Window) -> Self {
        let weights = window.weights(n);
        let sum = weights.iter().sum::<f64>();
        let sq = weights.iter().map(|v| v * v).sum::<f64>();
        Self {
            n,
            window,
            weights,
            gain: sum / n as f64,
            enbw: n as f64 * sq / (sum * sum),
            norm: 2. / sum,
        }
    }
    pub fn project(&self, x: &[f64]) -> Phasor {
        bin(&self.weights, x).scale(self.norm)
    }
    /// Direct definition at an arbitrary frequency, also used for the plotting control.
    pub fn direct(&self, x: &[f64], hz: f64) -> Phasor {
        assert!(x.len() >= self.n);
        let mut z = Phasor::default();
        for (j, (&w, &v)) in self.weights.iter().zip(x).enumerate() {
            let (s, c) = (-TAU * hz * j as f64 / FS).sin_cos();
            z.0 += w * v * c;
            z.1 += w * v * s;
        }
        z.scale(self.norm)
    }
}

// Folding a REAL sinusoid onto the quadratures keeps both spectral images.
// Reusing these two response vectors avoids synthesizing the tone for every trial.
pub struct Neighbour {
    pub mode: &'static str,
    pub gap: f64,
    cos: Phasor,
    sin: Phasor,
}
impl Neighbour {
    pub fn new(d: &Detector, fixed_bins: bool) -> Self {
        let (mode, gap) = if fixed_bins {
            ("bins", (4. / 3.) * FS / d.n as f64)
        } else {
            ("hz", GAP)
        };
        let (sin, cos): (Vec<_>, Vec<_>) = (0..d.n)
            .map(|j| (TAU * (TARGET - gap) * j as f64 / FS).sin_cos())
            .unzip();
        Self {
            mode,
            gap,
            cos: d.project(&cos),
            sin: d.project(&sin),
        }
    }
    pub fn at(&self, phase: f64) -> Phasor {
        let (s, c) = phase.sin_cos();
        self.cos.scale(c) + self.sin.scale(-s)
    }
    pub fn rms(&self) -> f64 {
        (0.5 * (self.cos.magnitude().powi(2) + self.sin.magnitude().powi(2))).sqrt()
    }
}

pub struct Stream(pub u64);
impl Stream {
    /// SplitMix64, with wrapping integer arithmetic.
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        ((self.next() >> 12) as f64 + 0.5) / ((1u64 << 52) as f64)
    }
    pub fn trial(&mut self, noise: &mut [f64; MAX_N]) -> (f64, f64) {
        let strong = TAU * self.uniform();
        let weak = TAU * self.uniform();
        for pair in noise.chunks_exact_mut(2) {
            let r = (-2.0 * self.uniform().ln()).sqrt() * SIGMA;
            let (s, c) = (TAU * self.uniform()).sin_cos();
            pair[0] = r * c;
            pair[1] = r * s;
        }
        (strong, weak)
    }
}

pub fn weak_vector(phase: f64) -> Phasor {
    let (s, c) = phase.sin_cos();
    Phasor(WEAK * c, WEAK * s)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-10, "{a} != {b}");
    }

    #[test]
    fn splitmix64_reference_sequence() {
        let mut s = Stream(0);
        assert_eq!(s.next(), 0xe220_a839_7b1d_cdaf);
        assert_eq!(s.next(), 0x6e78_9e6a_a1b9_65f4);
    }

    #[test]
    fn coherent_gain_enbw_and_unit_tone() {
        for n in LENGTHS {
            for (w, g, e) in [
                (Window::Rectangular, 1., 1.),
                (Window::Hann, 0.5, 1.5),
                (Window::Blackman, 0.42, 1.726_757_369_614_512),
            ] {
                let d = Detector::new(n, w);
                close(d.gain, g);
                close(d.enbw, e);
                for phi in [0., 0.91, 2.8] {
                    let x: Vec<_> = (0..n)
                        .map(|j| (TAU * TARGET * j as f64 / FS + phi).cos())
                        .collect();
                    let z = d.project(&x);
                    close(z.magnitude(), 1.);
                    close(z.0, phi.cos());
                    close(z.1, phi.sin());
                }
            }
        }
    }

    #[test]
    fn superposition_matches_real_samples_and_zero_padding() {
        let mut rng = Stream(1701);
        let mut noise = [0.; MAX_N];
        for _ in 0..3 {
            let (a, b) = rng.trial(&mut noise);
            for n in LENGTHS {
                for w in WINDOWS {
                    let d = Detector::new(n, w);
                    for control in [false, true] {
                        let tone = Neighbour::new(&d, control);
                        let expected = d.project(&noise) + tone.at(a) + weak_vector(b);
                        let x: Vec<f64> = (0..n)
                            .map(|j| {
                                let t = TAU * j as f64 / FS;
                                noise[j]
                                    + ((TARGET - tone.gap) * t + a).cos()
                                    + WEAK * (TARGET * t + b).cos()
                            })
                            .collect();
                        let actual = d.direct(&x, TARGET);
                        close(actual.0, expected.0);
                        close(actual.1, expected.1);
                        let mut padded: Vec<_> =
                            x.iter().zip(&d.weights).map(|(s, w)| s * w).collect();
                        padded.resize(8 * n, 0.);
                        let mut z = Phasor::default();
                        let k = 8 * (n / 4);
                        for (j, sample) in padded.iter().enumerate() {
                            let (s, c) =
                                (-TAU * k as f64 * j as f64 / padded.len() as f64).sin_cos();
                            z.0 += sample * c;
                            z.1 += sample * s;
                        }
                        close(z.scale(d.norm).magnitude(), expected.magnitude());
                    }
                }
            }
        }
    }
}
