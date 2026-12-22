//! Estimating area at equal counts. See README and notes/protocol.md.
mod model;
mod rng;
mod stats;
#[cfg(test)]
mod tests;

use model::*;
use rng::{block, Stream, DEFAULT_SEED};
use stats::{bootstrap, tails, Moments, Summary, BOOT};
use std::collections::BTreeMap;
use std::env;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::process::ExitCode;

type Csv = BufWriter<File>;
type Scores = [Vec<Moments>; 3];

fn csv(dir: &Path, name: &str, header: &str) -> io::Result<Csv> {
    let mut w = BufWriter::with_capacity(131072, File::create_new(dir.join(name))?);
    writeln!(w, "{header}")?;
    Ok(w)
}

struct Tables {
    trials: Csv,
    summary: Csv,
    worst: Csv,
    pooled: Csv,
    contrasts: Csv,
    laws: Csv,
    fixed: Csv,
    fixed_trials: Csv,
    points: Csv,
}
impl Tables {
    fn new(dir: &Path) -> io::Result<Self> {
        Ok(Self{
            trials:csv(dir,"trials.csv","case,n,trial,grid,iid,jitter")?,
            summary:csv(dir,"summary.csv","case,family,n,method,trials,bias,bias_lo,bias_hi,rmse,rmse_lo,rmse_hi,mae,p95_abs,rate_ge_10pp,max_abs,worst_trial")?,
            worst:csv(dir,"worst.csv","case,family,n,method,trial,dx,dy,phase,hits,area,estimate,error,abs_error,stream_base")?,
            pooled:csv(dir,"pooled.csv","family,n,method,cases,trials,bias,bias_lo,bias_hi,rmse,rmse_lo,rmse_hi")?,
            contrasts:csv(dir,"contrasts.csv","family,n,method_a,method_b,rmse_a_minus_b,lo,hi,bootstrap_reps")?,
            laws:csv(dir,"stripe_law.csv","case,n,m,low_hits,high_hits,prob_strict_upper,exact_grid_rmse")?,
            fixed:csv(dir,"fixed.csv","case,family,n,scene,dx,dy,phase,method,trials,bias,bias_lo,bias_hi,rmse,rmse_lo,rmse_hi")?,
            fixed_trials:csv(dir,"fixed_trials.csv","case,n,scene,trial,iid,jitter")?,
            points:csv(dir,"points.csv","case,n,scene,trial,method,index,x,y,hit")?,
        })
    }
    fn finish(mut self) -> io::Result<()> {
        for w in [
            &mut self.trials,
            &mut self.summary,
            &mut self.worst,
            &mut self.pooled,
            &mut self.contrasts,
            &mut self.laws,
            &mut self.fixed,
            &mut self.fixed_trials,
            &mut self.points,
        ] {
            w.flush()?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct Run {
    stage: Stage,
    seed: u64,
}

impl Run {
    fn base(self, c: &Case, n: usize, kind: u8, trial: usize) -> u64 {
        block(self.stage as u8, c.id, n, kind, trial)
    }

    fn fixed(self, c: &Case, t: &mut Tables) -> io::Result<()> {
        let n = FIXED_N;
        let size = (n * n) as f64;
        let (name, family, area) = (&c.name, c.shape.family(), c.shape.area());
        let num = if family == "stripe" { 2 } else { 1 };
        for idx in 0..num {
            let s = Scene::fixed(idx);
            let placed = c.shape.place(s);
            let phase = if family == "stripe" {
                s.phase.to_string()
            } else {
                String::new()
            };
            let desc = format!("{name},{family},{n},{idx},0,0,{phase}");
            let grid = count::<0>(placed, n, 0, 0);
            let e = grid as f64 / size - area;
            // The grid is evaluated once. Empty fields mean no sampling interval.
            writeln!(t.fixed, "{desc},grid,1,{e:.17},,,{:.17},,", e.abs())?;
            let mut scores = [
                Vec::with_capacity(FIXED_TRIALS),
                Vec::with_capacity(FIXED_TRIALS),
            ];
            let kind = 3 + 2 * (idx as u8);
            for j in 0..FIXED_TRIALS {
                let iid = count::<1>(placed, n, self.seed, self.base(c, n, kind, j));
                let jitter = count::<2>(placed, n, self.seed, self.base(c, n, kind + 1, j));
                scores[0].push(Moments::of(iid as f64 / size - area));
                scores[1].push(Moments::of(jitter as f64 / size - area));
                writeln!(t.fixed_trials, "{name},{n},{idx},{j},{iid},{jitter}")?;
                if j == 0
                    && matches!(
                        name.as_str(),
                        "stripe_25_0_20"
                            | "stripe_24_7_20"
                            | "rect_2_01"
                            | "rect_2_45"
                            | "disk_2"
                            | "ring_2"
                    )
                {
                    // Export actual first-trial positions. Check that exported hits reproduce the estimate.
                    for (method, expected) in [grid, iid, jitter].into_iter().enumerate() {
                        let base = if method == 0 {
                            0
                        } else {
                            self.base(c, n, kind + method as u8 - 1, j)
                        };
                        let r = Stream::new(self.seed, base);
                        let mut points = Vec::with_capacity(n * n);
                        let push = |x: f64, y: f64| points.push((x, y, placed.inside(x, y) as u32));
                        match method {
                            0 => visit::<0>(n, r, push),
                            1 => visit::<1>(n, r, push),
                            _ => visit::<2>(n, r, push),
                        }
                        assert_eq!(points.iter().map(|p| p.2).sum::<u32>(), expected);
                        for (i, (x, y, hit)) in points.into_iter().enumerate() {
                            writeln!(
                                t.points,
                                "{name},{n},{idx},{j},{},{i},{x:.17},{y:.17},{hit}",
                                METHODS[method]
                            )?;
                        }
                    }
                }
            }
            for (i, v) in scores.iter().enumerate() {
                writeln!(
                    t.fixed,
                    "{desc},{},{FIXED_TRIALS},{}",
                    METHODS[i + 1],
                    Summary::new(v).fields()
                )?;
            }
        }
        Ok(())
    }

    fn random(self, c: &Case, n: usize, scenes: &[Scene], t: &mut Tables) -> io::Result<Scores> {
        let (name, family, area) = (&c.name, c.shape.family(), c.shape.area());
        let size = (n * n) as f64;
        let law = if let Shape::Stripe { a, b, percent } = c.shape {
            let l = stripe_law(n, a, b, percent);
            writeln!(
                t.laws,
                "{name},{n},{},{},{},{:.17},{:.17}",
                l.m, l.low_hits, l.high_hits, l.prob_high, l.rmse
            )?;
            Some(l)
        } else {
            None
        };
        let mut scores: Scores = std::array::from_fn(|_| Vec::with_capacity(SHIFTS));
        let mut all = Vec::with_capacity(SHIFTS);
        for (j, s) in scenes.iter().enumerate() {
            let p = c.shape.place(*s);
            let grid = count::<0>(p, n, 0, 0);
            let iid = count::<1>(p, n, self.seed, self.base(c, n, 1, j));
            let jitter = count::<2>(p, n, self.seed, self.base(c, n, 2, j));
            if let Some(l) = law {
                assert!(
                    grid as usize == l.low_hits || grid as usize == l.high_hits,
                    "Unexpected lattice count {grid} in {name} n={n} trial={j}"
                );
            }
            let hits = [grid, iid, jitter];
            for i in 0..3 {
                scores[i].push(Moments::of(hits[i] as f64 / size - area));
            }
            all.push(hits);
            writeln!(t.trials, "{name},{n},{j},{grid},{iid},{jitter}")?;
        }
        for (k, v) in scores.iter().enumerate() {
            let method = METHODS[k];
            let desc = format!("{name},{family},{n},{method}");
            let a = tails(v);
            let j = a.worst;
            let abs = v[j].e.abs();
            writeln!(
                t.summary,
                "{desc},{SHIFTS},{},{:.17},{:.17},{:.17},{abs:.17},{j}",
                Summary::new(v).fields(),
                a.mae,
                a.p95,
                a.rate
            )?;
            let s = scenes[j];
            let stream = if k == 0 {
                String::new()
            } else {
                format!("0x{:016x}", self.base(c, n, k as u8, j))
            };
            let hits = all[j][k];
            let (sx, sy, sp) = if family == "stripe" {
                (String::new(), String::new(), s.phase.to_string())
            } else {
                (s.dx.to_string(), s.dy.to_string(), String::new())
            };
            writeln!(
                t.worst,
                "{desc},{j},{sx},{sy},{sp},{hits},{area:.17},{:.17},{:.17},{abs:.17},{stream}",
                hits as f64 / size,
                v[j].e
            )?;
        }
        Ok(scores)
    }

    fn execute(self, dir: &Path) -> io::Result<()> {
        // Never overwrite an earlier result. No output directory is opened
        // before the stage and the seed have been parsed successfully.
        fs::create_dir(dir)?;
        let cases = cases(self.stage);
        let mut definitions = csv(
            dir,
            "cases.csv",
            "case,family,radius,inner,width,height,angle_deg,a,b,duty,area,id",
        )?;
        let mut offsets = csv(dir, "scenes.csv", "trial,dx,dy,phase")?;
        let mut t = Tables::new(dir)?;
        let mut scenes = Vec::with_capacity(SHIFTS);
        for j in 0..SHIFTS {
            let s = Scene::random(self.stage, j, self.seed);
            writeln!(offsets, "{j},{},{},{}", s.dx, s.dy, s.phase)?;
            scenes.push(s);
        }
        for c in &cases {
            c.record(&mut definitions)?;
            self.fixed(c, &mut t)?;
        }
        definitions.flush()?;
        offsets.flush()?;
        for n in SIDES {
            let mut by_family = BTreeMap::<&str, (usize, Scores)>::new();
            for c in &cases {
                let scores = self.random(c, n, &scenes, &mut t)?;
                let (num, pooled) = by_family.entry(c.shape.family()).or_insert_with(|| {
                    (0, std::array::from_fn(|_| vec![Moments::default(); SHIFTS]))
                });
                *num += 1;
                for (dest, src) in pooled.iter_mut().zip(scores) {
                    for (m, value) in dest.iter_mut().zip(src) {
                        m.add(value);
                    }
                }
            }
            for (family, (num, mut pooled)) in by_family {
                for (i, v) in pooled.iter_mut().enumerate() {
                    for m in v.iter_mut() {
                        m.divide(num);
                    }
                    writeln!(
                        t.pooled,
                        "{family},{n},{},{num},{SHIFTS},{}",
                        METHODS[i],
                        Summary::new(v).fields()
                    )?;
                }
                if n == 100 && matches!(family, "disk" | "annulus") {
                    for ((a, b), d) in [(0, 1), (0, 2), (2, 1)]
                        .into_iter()
                        .zip(bootstrap(self.stage, self.seed, &pooled))
                    {
                        writeln!(
                            t.contrasts,
                            "{family},{n},{},{},{:.17},{:.17},{:.17},{BOOT}",
                            METHODS[a], METHODS[b], d.est, d.lo, d.hi
                        )?;
                    }
                }
            }
            eprintln!(
                "{}   {n:>3} x {n:<3}   {} configurations complete",
                self.stage.name(),
                cases.len()
            );
        }
        t.finish()?;
        let mut meta = csv(
            dir,
            "run.csv",
            "stage,seed,shifts,fixed_trials,case_count,random_scenes,random_point_tests",
        )?;
        let per_method: usize = SIDES.iter().map(|n| n * n).sum::<usize>() * SHIFTS * cases.len();
        writeln!(
            meta,
            "{},0x{:016x},{SHIFTS},{FIXED_TRIALS},{},{},{}",
            self.stage.name(),
            self.seed,
            cases.len(),
            cases.len() * SHIFTS * SIDES.len(),
            3_u64 * per_method as u64
        )?;
        meta.flush()
    }
}

fn parse_seed(s: &str) -> Result<u64, std::num::ParseIntError> {
    if let Some(hex) = s.strip_prefix("0x") {
        u64::from_str_radix(hex, 16)
    } else {
        s.parse()
    }
}

fn cli() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().skip(1).collect();
    const USAGE: &str =
        "Usage: phase-study <main|holdout> NEW_OUTPUT_DIRECTORY [0xHEX_SEED|DECIMAL_SEED]";
    if args.len() == 1 && matches!(args[0].as_str(), "-h" | "--help") {
        println!("{USAGE}\nDefault seed: 0x{DEFAULT_SEED:016x}");
        return Ok(());
    }
    if !(2..=3).contains(&args.len()) {
        return Err(USAGE.into());
    }
    let stage = match args[0].as_str() {
        "main" => Stage::Main,
        "holdout" => Stage::Holdout,
        _ => return Err(USAGE.into()),
    };
    let seed = args
        .get(2)
        .map(|s| parse_seed(s))
        .transpose()?
        .unwrap_or(DEFAULT_SEED);
    Run { stage, seed }.execute(Path::new(&args[1]))?;
    Ok(())
}

fn main() -> ExitCode {
    match cli() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("phase-study: {e}");
            ExitCode::FAILURE
        }
    }
}
