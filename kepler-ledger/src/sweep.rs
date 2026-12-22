use crate::dynamics::*;
use crate::stats::*;
use std::f64::consts::TAU;
use std::fs::File;
use std::io::BufWriter;
use std::io::{self, Write};
use std::path::Path;

pub type Sink = BufWriter<File>;
pub fn output(dir: &Path, name: &str, header: &str) -> io::Result<Sink> {
    let mut w = BufWriter::new(File::create_new(dir.join(name))?);
    writeln!(w, "{header}")?;
    Ok(w)
}
pub const ECC: [f64; 4] = [0.0, 0.3, 0.6, 0.8];
const LEVELS: [usize; 4] = [128, 256, 512, 1024];
const HORIZONS: [usize; 4] = [1, 10, 100, 1000];
const BASE: &str = "arm,method,e,k,b,t";
const FIELDS:&str="steps_planned,calls_planned,steps,calls,h,status,stop_periods,x,y,vx,vy,phase_rms,phase_end,phase_max,pos_end,energy_end,energy_max,angular_end,angular_max,energy_min_signed,energy_max_signed,angular_min_signed,angular_max_signed,energy_class,energy_span,energy_decile,energy_range,energy_slope_first,energy_slope_last,angular_class,angular_span,angular_decile,angular_range,angular_slope_first,angular_slope_last,samples,explicit_nonincreasing,max_abs_step_rad,max_local_rad";
#[derive(Clone, Copy)]
pub struct Case {
    pub work: bool,
    pub method: Method,
    pub e: f64,
    pub k: usize,
    pub b: usize,
    pub t: usize,
}
impl Case {
    fn key(self) -> String {
        format!(
            "{},{},{},{},{},{}",
            if self.work { "work" } else { "step" },
            self.method.name(),
            if ECC.contains(&self.e) {
                format!("{:.1}", self.e)
            } else {
                format!("{:.2}", self.e)
            },
            self.k,
            self.b,
            self.t
        )
    }
    fn trace(self) -> bool {
        self.t == 1000
            && matches!(
                ((self.e * 10.0).round() as i32, self.k, self.b),
                (0, 0, 256) | (3, 1, 256) | (6, 2, 512) | (8, 0, 1024)
            )
    }
    fn plan(self) -> (usize, usize, f64) {
        let n = self.method.steps(self.work, self.b * self.t);
        let calls = self.method.cost(n);
        if self.work {
            assert_eq!(calls, self.b * self.t);
        }
        let h = if self.work && self.method == Method::Verlet {
            TAU * self.t as f64 / n as f64
        } else {
            TAU / (n / self.t) as f64
        };
        (n, calls, h)
    }
}
pub struct Data {
    runs: Sink,
    cycles: Box<dyn Write>,
    samples: Box<dyn Write>,
    all: bool,
}
impl Data {
    pub fn new(dir: &Path, all: bool, trace: bool) -> io::Result<Self> {
        let extra = |name: &str, fields: &str| -> io::Result<Box<dyn Write>> {
            if trace {
                Ok(Box::new(output(dir, name, &format!("{BASE},{fields}"))?))
            } else {
                Ok(Box::new(io::sink()))
            }
        };
        Ok(Data {
            runs:output(dir,"runs.csv",&format!("{BASE},{FIELDS}"))?,
            cycles:extra("cycles.csv","period,energy_mean,energy_lo,energy_hi,angular_mean,angular_lo,angular_hi,phase_end,phase_rms,phase_rms_period")?,
            samples:extra("samples.csv","sample,periods,x,y,x_exact,y_exact,phase_error")?,
            all
        })
    }
    pub fn flush(&mut self) -> io::Result<()> {
        self.runs.flush()?;
        self.cycles.flush()?;
        self.samples.flush()
    }
}
pub fn run(c: Case, data: &mut Data, rate: usize) -> io::Result<bool> {
    let key = c.key();
    let (n, cost, h) = c.plan();
    let start_m = TAU * c.k as f64 / 8.0;
    let (initial, theta0, _) = kepler(c.e, start_m);
    let l0 = (1.0 - c.e * c.e).sqrt();
    // Tabulate only one period, then restore the exact number of turns.
    let mut reference = Vec::with_capacity(rate);
    for j in 1..=rate {
        let (st, angle, _) = kepler(c.e, start_m + TAU * j as f64 / rate as f64);
        if j == rate {
            reference.push((initial.q, TAU));
        } else {
            reference.push((st.q, angle - theta0));
        }
    }
    let mut z = initial;
    let mut engine = Stepper::new(c.method, h, z);
    let mut en = Monitor::start((z.energy() + 0.5) * 2.0);
    let mut an = Monitor::start((z.angular() - l0) / l0);
    let mut phase = Phase::default();
    let mut per_phase = Phase::default();
    let mut angle = Sum::default();
    let mut status = guard(z, h, 0.0);
    let mut steps = 0;
    let mut noninc = 0;
    let mut peak_delta = 0.0_f64;
    let mut peak_rate = h * z.angular() / z.q.dot(z.q);
    let m = rate * c.t;
    let mut period = 1usize;
    let mut checkpoint: Option<(Measure, Measure)> = None;
    for i in 1..=n {
        if status != "ok" {
            break;
        }
        steps = i;
        let prev = z;
        z = engine.step(prev);
        let d = prev.q.angle_to(z.q);
        status = guard(z, h, d);
        peak_delta = peak_delta.max(d.abs());
        peak_rate = peak_rate.max(h * z.angular() / z.q.dot(z.q));
        if status != "ok" {
            break;
        }
        if c.method == Method::Explicit && z.angular() <= prev.angular() {
            noninc += 1;
        }
        let before = angle.value;
        angle.add(d);
        en.push((z.energy() + 0.5) * 2.0);
        an.push((z.angular() - l0) / l0);
        // The last endpoint assigned to this exact period can precede
        // its final sample by one step for the C-1 Verlet grid.
        if (i + 1) as u64 * c.t as u64 > period as u64 * n as u64 {
            checkpoint = Some((en.finish(), an.finish()));
            period += 1;
        }
        let boundary = (i as u64) * (m as u64);
        while phase.n < m && (phase.n + 1) as u64 * n as u64 <= boundary {
            let j = phase.n + 1;
            let p = (j - 1) / rate;
            let target = j as u64 * n as u64;
            let (q, rot) = if target == boundary {
                (z.q, angle.value)
            } else {
                let u = (target - (i - 1) as u64 * m as u64) as f64 / m as f64;
                let q = hermite(prev, z, h, u);
                (q, before + prev.q.angle_to(q))
            };
            let (qref, ref_rot) = reference[(j - 1) % rate];
            let err = ((rot - p as f64 * TAU) - ref_rot) / TAU;
            phase.push(err);
            per_phase.push(err);
            if c.trace() && (p < 2 || p >= c.t - 2) {
                writeln!(
                    data.samples,
                    "{key},{j},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    j as f64 / rate as f64,
                    q.0,
                    q.1,
                    qref.0,
                    qref.1,
                    err
                )?;
            }
            if j % rate == 0 {
                let (e, l) = checkpoint.take().expect("missing period boundary");
                let k = p + 1;
                if data.all
                    || c.trace()
                    || matches!(k, 1 | 2 | 5 | 10 | 20 | 50 | 100 | 200 | 500 | 1000)
                {
                    writeln!(data.cycles,"{key},{k},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",e.avg,e.lo,e.hi,l.avg,l.lo,l.hi,phase.last,phase.rms(),per_phase.rms())?;
                }
                per_phase = Phase::default();
            }
        }
    }
    let calls = engine.calls;
    assert_eq!(calls, c.method.cost(steps));
    let stop = steps as f64 * c.t as f64 / n as f64;
    write!(data.runs,"{key},{n},{cost},{steps},{calls},{h:.17e},{status},{stop:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",z.q.0,z.q.1,z.v.0,z.v.1)?;
    if status == "ok" {
        assert_eq!((calls, steps, phase.n, period), (cost, n, m, c.t + 1));
        assert!(checkpoint.is_none());
        write!(
            data.runs,
            ",{:.17e},{:.17e},{:.17e},{:.17e}",
            phase.rms(),
            phase.last,
            phase.max,
            (z.q - initial.q).len()
        )?;
        write!(
            data.runs,
            ",{:.17e},{:.17e},{:.17e},{:.17e}",
            (z.energy() + 0.5) * 2.0,
            en.max_abs(),
            (z.angular() - l0) / l0,
            an.max_abs()
        )?;
        write!(
            data.runs,
            ",{:.17e},{:.17e},{:.17e},{:.17e}",
            en.lo, en.hi, an.lo, an.hi
        )?;
        for d in [en.summary(), an.summary()] {
            write!(
                data.runs,
                ",{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                d.class, d.span, d.decile, d.range, d.slope_first, d.slope_last
            )?;
        }
    } else {
        write!(data.runs, "{}", ",".repeat(24))?;
    }
    writeln!(
        data.runs,
        ",{},{noninc},{peak_delta:.17e},{peak_rate:.17e}",
        phase.n
    )?;
    Ok(status == "ok")
}
pub fn sweep(dir: &Path, all: bool, rate: usize) -> io::Result<()> {
    let mut data = Data::new(dir, all, rate == 32)?;
    let mut total = 0;
    let mut success = 0;
    for work in [false, true] {
        for e in ECC {
            for k in 0..8 {
                for b in LEVELS {
                    for t in HORIZONS {
                        for method in METHODS {
                            let c = Case {
                                work,
                                method,
                                e,
                                k,
                                b,
                                t,
                            };
                            if run(c, &mut data, rate)? {
                                success += 1;
                            }
                            total += 1;
                        }
                    }
                }
            }
            data.flush()?;
            eprintln!(
                "{} e={e:.1} cumulative {success}/{total} complete",
                if work { "work" } else { "step" }
            );
        }
    }
    assert_eq!(total, 4096);
    Ok(())
}

/// Independently restarted, exactly charged horizon scans. No use of
/// prefixes of longer Verlet runs whose step sizes would be different.
pub fn followup(dir: &Path) -> io::Result<()> {
    let mut data = Data::new(dir, false, false)?;
    let mut horizons: Vec<usize> = (1..=10).collect();
    loop {
        let next = (5 * horizons.last().unwrap() + 3) / 4;
        if next > 2048 {
            break;
        }
        horizons.push(next);
    }
    let detail: Vec<usize> = (1..=80).collect();
    let mut count = 0;
    for e in [0.3, 0.15, 0.25, 0.35, 0.45, 0.55] {
        let ts = if e == 0.3 { &detail } else { &horizons };
        for b in [256, 384, 512] {
            if e == 0.3 && b != 256 {
                continue;
            }
            for &t in ts {
                for k in 0..8 {
                    for method in [Method::Verlet, Method::Rk4] {
                        run(
                            Case {
                                work: true,
                                method,
                                e,
                                k,
                                b,
                                t,
                            },
                            &mut data,
                            32,
                        )?;
                        count += 1;
                    }
                }
            }
        }
        data.flush()?;
        eprintln!("Follow-up e={e:.2}, {count} cumulative rows");
    }
    Ok(())
}

/// Exploratory integer refinement of the measured geometric brackets.
/// REFINEMENT.md records which results were known before these ranges.
pub fn refine(dir: &Path) -> io::Result<()> {
    let mut data = Data::new(dir, false, false)?;
    let mut total = 0;
    for (e, b, start, end) in [
        (0.15, 256, 109, 137),
        (0.15, 384, 337, 422),
        (0.15, 512, 825, 1032),
        (0.25, 256, 35, 44),
        (0.25, 384, 109, 137),
        (0.25, 512, 269, 337),
        (0.35, 256, 10, 13),
        (0.35, 384, 35, 44),
        (0.35, 512, 87, 109),
        (0.45, 384, 10, 13),
        (0.45, 512, 22, 28),
    ] {
        for t in start..=end {
            for k in 0..8 {
                for method in [Method::Verlet, Method::Rk4] {
                    run(
                        Case {
                            work: true,
                            method,
                            e,
                            k,
                            b,
                            t,
                        },
                        &mut data,
                        32,
                    )?;
                    total += 1;
                }
            }
        }
        data.flush()?;
        eprintln!("Bracket e={e:.2} B={b} T={start}..{end}, {total} cumulative rows");
    }
    Ok(())
}
