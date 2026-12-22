#[derive(Default, Clone, Copy, Debug)]
pub struct Sum {
    pub value: f64,
    correction: f64,
}
impl Sum {
    pub fn add(&mut self, item: f64) {
        let adj = item - self.correction;
        let t = self.value + adj;
        self.correction = (t - self.value) - adj;
        self.value = t;
    }
}
#[derive(Default, Clone, Copy)]
pub struct Measure {
    pub lo: f64,
    pub hi: f64,
    pub avg: f64,
}
impl Measure {
    pub fn range(self) -> f64 {
        self.hi - self.lo
    }
}

#[derive(Default)]
pub struct Block {
    count: usize,
    sum: Sum,
    pub lo: f64,
    pub hi: f64,
}
impl Block {
    pub fn push(&mut self, x: f64) {
        if self.count == 0 {
            self.lo = x;
            self.hi = x;
        }
        self.lo = self.lo.min(x);
        self.hi = self.hi.max(x);
        self.sum.add(x);
        self.count += 1;
    }
    pub fn finish(&self) -> Measure {
        assert!(self.count > 0);
        Measure {
            lo: self.lo,
            hi: self.hi,
            avg: self.sum.value / self.count as f64,
        }
    }
}
#[derive(Default)]
pub struct Monitor {
    pub lo: f64,
    pub hi: f64,
    block: Block,
    pub series: Vec<Measure>,
}
impl Monitor {
    pub fn start(x: f64) -> Self {
        Self {
            lo: x,
            hi: x,
            ..Self::default()
        }
    }
    #[inline]
    pub fn push(&mut self, x: f64) {
        self.lo = self.lo.min(x);
        self.hi = self.hi.max(x);
        self.block.push(x);
    }
    pub fn finish(&mut self) -> Measure {
        let m = self.block.finish();
        self.series.push(m);
        self.block = Block::default();
        m
    }
    pub fn max_abs(&self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    pub fn summary(&self) -> Diagnostics {
        summarize(&self.series, self.max_abs())
    }
}
fn avg(s: &[Measure]) -> f64 {
    let mut sum = Sum::default();
    for y in s {
        sum.add(y.avg);
    }
    sum.value / s.len() as f64
}
fn slope(s: &[Measure]) -> f64 {
    if s.len() < 2 {
        return 0.0;
    }
    let n = s.len() as f64;
    let mean = avg(s);
    let mut cov = Sum::default();
    for (i, y) in s.iter().enumerate() {
        cov.add((i as f64 - (n - 1.0) / 2.0) * (y.avg - mean));
    }
    cov.value * 12.0 / (n * (n * n - 1.0))
}
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let m = v.len() / 2;
    0.5 * (v[m] + v[(v.len() - 1) / 2])
}
#[derive(Debug)]
pub struct Diagnostics {
    pub class: &'static str,
    pub span: f64,
    pub decile: f64,
    pub range: f64,
    pub slope_first: f64,
    pub slope_last: f64,
}
fn summarize(s: &[Measure], peak: f64) -> Diagnostics {
    let n = s.len();
    let d = (n / 10).max(1);
    let decile = avg(&s[n - d..]) - avg(&s[..d]);
    let span = slope(s) * (n - 1) as f64;
    let slope_first = slope(&s[..n / 2]);
    let slope_last = slope(&s[n / 2..]);
    let range = median(s.iter().map(|m| m.range()).collect());
    let lim = (range * 2.0).max(1e-11);
    let small = (range * 0.25).max(1e-11);
    let class = if n < 10 {
        "short"
    } else if peak <= 1e-11 {
        "floor"
    } else if span.abs() > lim
        && decile.abs() > lim
        && span * decile > 0.0
        && span * slope_first > 0.0
        && span * slope_last > 0.0
    {
        "drift"
    } else if span.abs() <= small && decile.abs() <= small {
        "oscillatory"
    } else {
        "mixed"
    };
    Diagnostics {
        class,
        span,
        decile,
        range,
        slope_first,
        slope_last,
    }
}
#[derive(Default)]
pub struct Phase {
    pub n: usize,
    ss: Sum,
    pub max: f64,
    pub last: f64,
}
impl Phase {
    pub fn push(&mut self, x: f64) {
        self.n += 1;
        self.ss.add(x * x);
        self.max = self.max.max(x.abs());
        self.last = x;
    }
    pub fn rms(&self) -> f64 {
        assert!(self.n > 0);
        (self.ss.value / (self.n as f64)).sqrt()
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn classification_is_finite_window() {
        for (slope, spread, class) in [
            (1e-5, 0.0, "drift"),
            (-1e-5, 1e-6, "drift"),
            (0.0, 1e-3, "oscillatory"),
            (1e-5, 1e-3, "mixed"),
            (1e-15, 1e-15, "floor"),
        ] {
            let mut m = Monitor::default();
            for i in 0..100 {
                let y = i as f64 * slope;
                m.push(y - spread / 2.0);
                m.push(y + spread / 2.0);
                m.finish();
            }
            let d = m.summary();
            assert_eq!(d.class, class);
            assert!((d.span - 99.0 * slope).abs() < 1e-17);
        }
    }
    #[test]
    fn a_turnaround_is_not_drift() {
        let mut m = Monitor::default();
        for i in 0..100 {
            m.push(if i < 50 {
                i as f64
            } else {
                50.0 - 0.2 * (i - 50) as f64
            });
            m.finish();
        }
        assert_eq!(m.summary().class, "mixed");
    }
}
