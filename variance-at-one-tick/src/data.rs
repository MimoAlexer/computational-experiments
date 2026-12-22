//! Integer-lattice measurements and an exact two-stage reference.
use crate::Result;
use std::str::FromStr;

#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum Distribution {
    Uniform,
    Triangular,
    Alternating,
    Rare1,
    Rare2,
}

impl Distribution {
    pub fn label(self) -> &'static str {
        match self {
            Self::Uniform => "uniform",
            Self::Triangular => "triangular",
            Self::Alternating => "alternating",
            Self::Rare1 => "rare1",
            Self::Rare2 => "rare2",
        }
    }
}
impl FromStr for Distribution {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, String> {
        match s {
            "uniform" => Ok(Self::Uniform),
            "triangular" => Ok(Self::Triangular),
            "alternating" => Ok(Self::Alternating),
            "rare1" => Ok(Self::Rare1),
            "rare2" => Ok(Self::Rare2),
            _ => Err(format!("unknown distribution {s:?}")),
        }
    }
}

#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Order {
    Given,
    Ascending,
    Descending,
    Extremes,
}
pub const ALL_ORDERS: [Order; 4] = [
    Order::Given,
    Order::Ascending,
    Order::Descending,
    Order::Extremes,
];
impl Order {
    pub fn label(self) -> &'static str {
        match self {
            Self::Given => "given",
            Self::Ascending => "ascending",
            Self::Descending => "descending",
            Self::Extremes => "extremes",
        }
    }
    pub fn apply(self, values: &[f64]) -> Vec<f64> {
        let mut x = values.to_owned();
        if self != Self::Given {
            x.sort_unstable_by(f64::total_cmp);
        }
        match self {
            Self::Given | Self::Ascending => x,
            Self::Descending => {
                x.reverse();
                x
            }
            Self::Extremes => (0..x.len())
                .map(|i| {
                    if i % 2 == 0 {
                        x[i / 2]
                    } else {
                        x[x.len() - 1 - i / 2]
                    }
                })
                .collect(),
        }
    }
}
impl FromStr for Order {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, String> {
        ALL_ORDERS
            .into_iter()
            .find(|o| o.label() == s)
            .ok_or_else(|| format!("unknown order {s:?}"))
    }
}

pub struct SplitMix64(pub u64);
impl SplitMix64 {
    pub fn word(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn high12(&mut self) -> i64 {
        (self.word() >> 52) as i64
    }
}

#[derive(Debug, Copy, Clone)]
pub struct Spec {
    pub dist: Distribution,
    pub seed: u64,
    pub n: usize,
    pub p: u32,
    pub scale: i32,
    pub base_q: i32,
}
impl Spec {
    pub fn validate(self) -> Result<()> {
        if !(1..=65536).contains(&self.n) {
            return Err("n must be 1..65536".into());
        }
        if self.p > 58 {
            return Err("p must be 0..58".into());
        }
        if !(-12..=12).contains(&self.scale) {
            return Err("scale must be -12..12".into());
        }
        if !(-7..=7).contains(&self.base_q) {
            return Err("base-q must be -7..7".into());
        }
        Ok(())
    }
    pub fn step(self) -> f64 {
        2f64.powi(self.scale - 10)
    }
    pub fn base(self) -> f64 {
        self.base_q as f64 * 2f64.powi(self.p as i32 + self.scale - 2)
    }
    pub fn ticks(self) -> Vec<i64> {
        let mut rng = SplitMix64(self.seed);
        (0..self.n)
            .map(|i| match self.dist {
                Distribution::Uniform => rng.high12() - 2048,
                Distribution::Triangular => rng.high12() - rng.high12(),
                Distribution::Alternating => (i & 1) as i64,
                Distribution::Rare1 => i64::from(i + 1 < self.n),
                Distribution::Rare2 => 1 + i64::from(i + 1 < self.n),
            })
            .collect()
    }
}
/// D = n sum(t^2) - sum(t)^2. Variance is exactly D h^2/n^2.
/// The bound below implies n² max(t)² <= 2^58. We use i128 and
/// enable release overflow checks. The square is of the residual,
/// never of the potentially enormous baseline.
pub fn numerator(ticks: &[i64]) -> i128 {
    assert!((1..=65536).contains(&ticks.len()));
    let (mut s, mut q) = (0i128, 0i128);
    for &r in ticks {
        assert!(r.unsigned_abs() <= 8192);
        let t = r as i128;
        s += t;
        q += t * t;
    }
    let d = ticks.len() as i128 * q - s * s;
    assert!(d >= 0);
    d
}

#[derive(Debug)]
pub struct Sample {
    pub spec: Spec,
    pub latent: Vec<i64>,
    pub stored: Vec<i64>,
    pub x: Vec<f64>,
    pub latent_num: i128,
    pub stored_num: i128,
    pub changed: usize,
}
impl Sample {
    pub fn new(spec: Spec) -> Result<Self> {
        spec.validate()?;
        let (b, h) = (spec.base(), spec.step());
        let latent = spec.ticks();
        let mut x = Vec::with_capacity(spec.n);
        let mut stored = Vec::with_capacity(spec.n);
        let mut changed = 0;
        for &t in &latent {
            // Both operands are exact dyadics. This addition is the only
            // rounding between latent and delivered measurements.
            let v = b + t as f64 * h;
            let units = (v - b) / h;
            let u = units as i64;
            assert_eq!(u as f64, units);
            assert_eq!(v, b + u as f64 * h);
            changed += usize::from(u != t);
            x.push(v);
            stored.push(u);
        }
        Ok(Self {
            spec,
            latent_num: numerator(&latent),
            stored_num: numerator(&stored),
            latent,
            stored,
            x,
            changed,
        })
    }
    pub fn range_bound(&self) -> f64 {
        let d = (self.stored.iter().max().unwrap() - self.stored.iter().min().unwrap()) as f64
            * self.spec.step();
        d * d / 4.0
    }
}
