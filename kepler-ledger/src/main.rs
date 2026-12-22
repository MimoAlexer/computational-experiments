mod dynamics;
mod stats;
mod sweep;
#[cfg(test)]
mod tests;
use dynamics::*;
use stats::Sum;
use std::f64::consts::TAU;
use std::io::{self, Write};
use std::path::Path;

fn checks(dir: &Path) -> io::Result<()> {
    let mut out = sweep::output(
        dir,
        "checks.csv",
        "method,n,x,y,vx,vy,state_error,event_time,event_error",
    )?;
    let m = TAU / 8.0;
    let initial = kepler(0.3, m).0;
    let exact = kepler(0.3, m + 2.3).0;
    for method in METHODS {
        for n in [64, 128, 256, 512, 1024, 2048] {
            let mut z = initial;
            let mut solver = Stepper::new(method, 2.3 / n as f64, z);
            for _ in 0..n {
                z = solver.step(z);
            }
            assert_eq!(solver.calls, method.cost(n));
            write!(
                out,
                "{},{n},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                method.name(),
                z.q.0,
                z.q.1,
                z.v.0,
                z.v.1,
                z.distance(exact)
            )?;
            if let Some(t) = crossing(method, n, initial) {
                writeln!(out, ",{t:.17e},{:.17e}", t - 3.0 * TAU / 8.0)?;
            } else {
                writeln!(out, ",,")?;
            }
        }
    }
    out.flush()?;
    bias(dir, &[0.3, 0.6, 0.8], &[1024, 2048, 4096, 8192, 16384])
}

fn bias(dir: &Path, eccentricities: &[f64], levels: &[usize]) -> io::Result<()> {
    let mut out = sweep::output(
        dir,
        "bias.csv",
        "e,k,b,h,prediction,phase_end,phase_over_h,max_shifted_distance",
    )?;
    for &e in eccentricities {
        for k in 0..8 {
            let (initial, _, u) = kepler(e, k as f64 * TAU / 8.0);
            let coeff = if k % 4 == 0 {
                0.0
            } else {
                1.5 * e * u.sin() * (1.0 - e * e).sqrt() / (1.0 - e * u.cos()).powi(5)
            };
            for &n in levels {
                let h = TAU / n as f64;
                let mut z = initial;
                let mut w = State {
                    q: z.q,
                    v: z.v - z.q * (0.5 * h / z.q.len().powi(3)),
                };
                let mut s = Stepper::new(Method::Symplectic, h, z);
                let mut v = Stepper::new(Method::Verlet, h, w);
                let mut angle = Sum::default();
                let mut dist = 0.0_f64;
                for _ in 0..n {
                    let next = s.step(z);
                    w = v.step(w);
                    let d = z.q.angle_to(next.q);
                    assert_eq!(guard(next, h, d), "ok");
                    angle.add(d);
                    dist = dist.max((next.q - w.q).len());
                    z = next;
                }
                let err = (angle.value - TAU) / TAU;
                writeln!(
                    out,
                    "{e:.1},{k},{n},{h:.17e},{:.17e},{err:.17e},{:.17e},{dist:.17e}",
                    coeff * h,
                    err / h
                )?;
            }
        }
    }
    out.flush()
}
fn main() -> io::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3
        || !matches!(
            args[1].as_str(),
            "sweep" | "checks" | "dense" | "cycles" | "followup" | "refine"
        )
    {
        eprintln!(
            "Usage: kepler-ledger [sweep|checks|dense|cycles|followup|refine] NEW_OUTPUT_DIRECTORY"
        );
        std::process::exit(2);
    }
    let dir = Path::new(&args[2]);
    // No overwrite. A failed or interrupted run can be inspected separately.
    std::fs::create_dir(dir)?;
    match args[1].as_str() {
        "followup" => {
            bias(dir, &[0.8], &[32768, 65536, 131072])?;
            sweep::followup(dir)
        }
        "refine" => sweep::refine(dir),
        "dense" => sweep::sweep(dir, false, 128),
        "checks" => checks(dir),
        _ => {
            checks(dir)?;
            sweep::sweep(dir, args[1] == "cycles", 32)
        }
    }
}
