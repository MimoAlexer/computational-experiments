//! Single-purpose, fixed-protocol experiment. A new output directory is required.
mod dsp;
use dsp::*;
use std::f64::consts::TAU;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

const CAL: usize = 19_999;
const TEST: usize = 12_000;
const RANK: usize = 19_800; // one-based, 0.99*(CAL+1)
const SEED_CAL: u64 = 0xA17E_2026_1219_0001;
const SEED_TEST: u64 = 0xA17E_2026_1219_0002;
const METRICS: [&str; 6] = [
    "p_noise",
    "p_weak",
    "p_false_naive",
    "p_hit_naive",
    "p_false_matched",
    "p_hit_matched",
];

struct Cell {
    detector: Detector,
    tone: Neighbour,
    t_noise: f64,
    t_strong: f64,
    nulls: [Vec<f64>; 2],
    events: [usize; 6],
}

fn threshold(v: &mut [f64]) -> f64 {
    assert_eq!(v.len(), CAL);
    assert!(v.iter().all(|x| x.is_finite()));
    *v.select_nth_unstable_by(RANK - 1, f64::total_cmp).1
}

fn wilson(hits: usize, n: usize) -> (f64, f64) {
    let z: f64 = 1.959_963_984_540_054;
    let p = hits as f64 / n as f64;
    let q = z * z / n as f64;
    let c = (p + 0.5 * q) / (1. + q);
    let r = z * ((p * (1. - p) + 0.25 * q) / n as f64).sqrt() / (1. + q);
    ((c - r).max(0.), (c + r).min(1.))
}

impl Cell {
    fn new(n: usize, w: Window, control: bool) -> Self {
        let detector = Detector::new(n, w);
        let tone = Neighbour::new(&detector, control);
        Self {
            detector,
            tone,
            t_noise: 0.,
            t_strong: 0.,
            nulls: [Vec::with_capacity(CAL), Vec::with_capacity(CAL)],
            events: [0; 6],
        }
    }
    fn fit(&mut self) {
        self.t_noise = threshold(&mut self.nulls[0]);
        self.t_strong = threshold(&mut self.nulls[1]);
    }
    fn observe(
        &mut self,
        x: &[f64],
        strong_phase: f64,
        weak: Phasor,
        eval: bool,
        out: &mut impl Write,
    ) -> io::Result<()> {
        let z = self.detector.project(x);
        let zs = z + self.tone.at(strong_phase);
        let (r0, rs) = (z.magnitude(), zs.magnitude());
        if !eval {
            self.nulls[0].push(r0);
            self.nulls[1].push(rs);
            return writeln!(out, "{r0},,{rs},");
        }
        let (rw, rb) = ((z + weak).magnitude(), (zs + weak).magnitude());
        let (t0, ts) = (self.t_noise, self.t_strong);
        let outcomes = [r0 > t0, rw > t0, rs > t0, rb > t0, rs > ts, rb > ts];
        for (count, event) in self.events.iter_mut().zip(outcomes) {
            *count += usize::from(event);
        }
        writeln!(out, "{r0},{rw},{rs},{rb}")
    }
    fn write_summary(&self, summary: &mut impl Write, rates: &mut impl Write) -> io::Result<()> {
        let d = &self.detector;
        let (n, mode, window) = (d.n, self.tone.mode, d.window.name());
        let (gap, bins) = (self.tone.gap, self.tone.gap * n as f64 / FS);
        write!(
            summary,
            "{n},{mode},{gap},{bins},{window},{},{},{CAL},{TEST},{},{}",
            d.gain, d.enbw, self.t_noise, self.t_strong
        )?;
        for (metric, hits) in METRICS.iter().zip(self.events) {
            let p = hits as f64 / TEST as f64;
            let (lo, hi) = wilson(hits, TEST);
            write!(summary, ",{p}")?;
            writeln!(
                rates,
                "{n},{mode},{window},{metric},{hits},{TEST},{p},{lo},{hi}"
            )?;
        }
        writeln!(summary, ",{}", self.tone.rms())
    }
}

fn table(dir: &Path, name: &str, header: &str) -> io::Result<BufWriter<File>> {
    let mut file = BufWriter::new(File::create_new(dir.join(name))?);
    writeln!(file, "{header}")?;
    Ok(file)
}

fn spectra(dir: &Path) -> io::Result<()> {
    // Pure neighbour at phase zero, sampled at 1/8 Hz for plotting.
    // The native, 4x and 8x grids are subsets of these same frequencies.
    let mut out = table(dir, "spectra.csv", "n,window,hz,amplitude,native,pad4,pad8")?;
    for n in LENGTHS {
        let x: Vec<_> = (0..n)
            .map(|j| (TAU * (TARGET - GAP) * j as f64 / FS).cos())
            .collect();
        for window in WINDOWS {
            let d = Detector::new(n, window);
            for eighths in 992 * 8..=1040 * 8 {
                let hz = eighths as f64 / 8.;
                let stride = 8 * FS as usize / n;
                let on_grid = |k| usize::from(eighths % (stride / k) == 0);
                let amplitude = d.direct(&x, hz).magnitude();
                writeln!(
                    out,
                    "{n},{},{hz},{amplitude},{},{},{}",
                    window.name(),
                    on_grid(1),
                    on_grid(4),
                    on_grid(8)
                )?;
            }
        }
    }
    out.flush()
}

fn run(dir: &Path) -> io::Result<()> {
    // Never reuse an output directory, even if empty.
    fs::create_dir(dir)?;
    let mut cells = Vec::new();
    for n in LENGTHS {
        for control in [false, true] {
            if n == 512 && control {
                continue;
            }
            for window in WINDOWS {
                cells.push(Cell::new(n, window, control));
            }
        }
    }

    let mut raw = table(
        dir,
        "trials.csv",
        "split,trial,n,gap_mode,window,noise,weak,strong,both",
    )?;
    let mut x = [0.; MAX_N];
    for (split, seed, count, eval) in [
        ("cal", SEED_CAL, CAL, false),
        ("test", SEED_TEST, TEST, true),
    ] {
        let mut stream = Stream(seed);
        for id in 0..count {
            let (a, b) = stream.trial(&mut x);
            let weak = weak_vector(b);
            for c in &mut cells {
                write!(
                    raw,
                    "{split},{id},{},{},{},",
                    c.detector.n,
                    c.tone.mode,
                    c.detector.window.name()
                )?;
                c.observe(&x, a, weak, eval, &mut raw)?;
            }
        }
        if !eval {
            for c in &mut cells {
                c.fit();
            }
        }
        raw.flush()?;
    }
    let mut summary=table(dir,"summary.csv","n,gap_mode,gap_hz,gap_bins,window,gain,enbw,cal_n,test_n,t_noise,t_strong,p_noise,p_weak,p_false_naive,p_hit_naive,p_false_matched,p_hit_matched,leak_rms")?;
    let mut rates = table(
        dir,
        "rates.csv",
        "n,gap_mode,window,metric,hits,trials,rate,low95,high95",
    )?;
    for c in &cells {
        c.write_summary(&mut summary, &mut rates)?;
    }
    summary.flush()?;
    rates.flush()?;
    spectra(dir)?;
    let mut settings = table(dir, "settings.txt", "weak-tone 1.0.0")?;
    writeln!(settings,"sample_rate_hz={FS}\nlengths={LENGTHS:?}\ntarget_hz={TARGET}\ngap_hz={GAP}\ncontrol_gap_bins=4/3\nstrong_peak=1\nweak_peak={WEAK}\nnoise_sd={SIGMA}")?;
    writeln!(settings,"windows=rectangular,hann,blackman\nperiodic=true\ncal_n={CAL}\ntest_n={TEST}\nrank={RANK}\nseed_cal=0x{SEED_CAL:016X}\nseed_test=0x{SEED_TEST:016X}\nrng=SplitMix64+Box-Muller\nprecision=f64")?;
    settings.flush()?;
    println!(
        "Wrote {} paired design cells and {} trial scores (rows) to {}",
        cells.len(),
        cells.len() * (CAL + TEST),
        dir.display()
    );
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 1 || args[0].to_string_lossy().starts_with('-') {
        eprintln!("Usage: weak-tone NEW_OUTPUT_DIRECTORY");
        std::process::exit(2);
    }
    let path = Path::new(&args[0]);
    if let Err(err) = run(path) {
        eprintln!(
            "Cannot write {}: {err}. Use a new directory with an existing parent.",
            path.display()
        );
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rank_and_strict_exceedances() {
        let mut v: Vec<_> = (1..=CAL).rev().map(|x| x as f64).collect();
        let t = threshold(&mut v);
        assert_eq!(t, RANK as f64);
        assert_eq!(v.iter().filter(|x| **x > t).count(), 199);
        assert_eq!((CAL + 1 - RANK) * 100, CAL + 1);
    }
    #[test]
    fn wilson_endpoints() {
        let (lo, hi) = wilson(0, 100);
        assert!(lo < 1e-12 && (hi - 0.03699349820698568).abs() < 1e-12);
        let (a, b) = wilson(100, 100);
        assert!((a + hi - 1.).abs() < 1e-12 && (b - 1.).abs() < 1e-12);
    }
    #[test]
    fn off_grid_neighbour_on_grid_target() {
        for n in LENGTHS {
            let d = Detector::new(n, Window::Rectangular);
            for fixed in [true, false] {
                let t = Neighbour::new(&d, fixed);
                let target = TARGET * n as f64 / FS;
                let strong = (TARGET - t.gap) * n as f64 / FS;
                assert_eq!(target, n as f64 / 4.);
                assert!(((strong - strong.round()).abs() - 1. / 3.).abs() < 1e-10);
            }
        }
    }
}
