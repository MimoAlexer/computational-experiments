//! Block-level uncertainty and predeclared decisions.
use crate::measure::{Values, METRICS};
use crate::sample::METHODS;
use std::io::{self, Write};

pub type Block = [Values; 5];
pub const CONTRASTS: [(usize, usize); 7] = [(0, 2), (0, 3), (2, 3), (0, 1), (3, 4), (1, 2), (1, 4)];

pub struct Stats {
    pub mean: f64,
    pub sd: f64,
    pub se: f64,
}
impl Stats {
    pub fn new(x: &[f64]) -> Self {
        let n = x.len() as f64;
        assert!(n >= 2.);
        let mean = x.iter().sum::<f64>() / n;
        let sd = (x.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.)).sqrt();
        let se = sd / n.sqrt();
        Self { mean, sd, se }
    }
    pub fn bounds(&self, z: f64) -> (f64, f64) {
        (self.mean - z * self.se, self.mean + z * self.se)
    }
    fn csv(&self) -> String {
        let (lo, hi) = self.bounds(1.96);
        format!(
            "{:.12},{:.12},{:.12},{lo:.12},{hi:.12}",
            self.mean, self.sd, self.se
        )
    }
}
pub fn verdict(lo: f64, hi: f64) -> &'static str {
    if lo > 0. {
        "supports"
    } else if hi < 0. {
        "counterexample"
    } else {
        "inconclusive"
    }
}
pub fn summarize(
    prefix: &str,
    data: &[Block],
    primary_panel: bool,
    means: &mut impl Write,
    differences: &mut impl Write,
    primary: &mut impl Write,
) -> io::Result<()> {
    let n = data.len();
    for (k, label) in METRICS.iter().enumerate() {
        for (j, m) in METHODS.into_iter().enumerate() {
            let mut x = data.iter().map(|row| row[j][k]).collect::<Vec<_>>();
            let stats = Stats::new(&x);
            x.sort_unstable_by(f64::total_cmp);
            // Nearest-rank percentiles describe the observed spread of mazes.
            let q = |p: usize| x[(n * p).div_ceil(100) - 1];
            writeln!(
                means,
                "{prefix},{},{label},{n},{},{:.12},{:.12},{:.12}",
                m.name(),
                stats.csv(),
                q(5),
                q(50),
                q(95)
            )?;
        }
        for (a, b) in CONTRASTS {
            let d = data
                .iter()
                .map(|row| row[a][k] - row[b][k])
                .collect::<Vec<_>>();
            let below = d.iter().filter(|&&x| x < 0.).count();
            let above = d.iter().filter(|&&x| x > 0.).count();
            let equal = n - below - above;
            let (left, right) = (METHODS[a].name(), METHODS[b].name());
            let stats = Stats::new(&d);
            writeln!(
                differences,
                "{prefix},{left},{right},{label},{n},{},{below},{equal},{above}",
                stats.csv()
            )?;
            if primary_panel && k < 4 && a == 0 && (b == 2 || b == 3) {
                let (positive, negative, effect, reversals) = if k == 0 {
                    (right, left, -stats.mean, above)
                } else {
                    (left, right, stats.mean, below)
                };
                let (lo, hi) = (effect - 3.5 * stats.se, effect + 3.5 * stats.se);
                writeln!(primary,"{prefix},{label},{positive},{negative},{n},{effect:.12},{:.12},{lo:.12},{hi:.12},{reversals},{equal},{}",stats.se,verdict(lo,hi))?;
            }
        }
    }
    Ok(())
}
