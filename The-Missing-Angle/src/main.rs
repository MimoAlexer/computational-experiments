//! Angular debt. No dependencies. Command: angular calibration|held OUT_DIR
mod geometry;
mod solver;
use geometry::*;
use solver::*;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

fn emit(out: &mut impl Write, key: &str, w: &Witness, c: &Case, grid: bool) {
    let len = euclidean(&w.path);
    assert_eq!(w.path[0], c.start);
    assert_eq!(w.path.last(), Some(&c.end));
    assert!(w
        .path
        .windows(2)
        .all(|p| c.clear(p[0], p[1]) && p[0] != p[1]));
    assert!(w.cost + 1e-9 >= len);
    if grid {
        assert!((w.cost - len).abs() < 1e-9);
    }
    let encoded = w
        .path
        .iter()
        .map(|p| format!("{}:{}", p.0, p.1))
        .collect::<Vec<_>>()
        .join(" ");
    writeln!(
        out,
        "{},{:.15},{:.15},{},{},{},{}",
        key,
        w.cost,
        len,
        turns(&w.path),
        w.settled,
        w.attempts,
        encoded
    )
    .unwrap();
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert!(
        args.len() == 3 && matches!(args[1].as_str(), "calibration" | "held"),
        "usage: angular calibration|held OUT_DIR"
    );
    let panel = &args[1];
    let out = Path::new(&args[2]);
    fs::create_dir_all(out).unwrap();
    let input = fs::read_to_string("protocol/cases.csv").unwrap();
    let cases = load_cases(&input, panel);
    assert_eq!(cases.len(), if panel == "held" { 12 } else { 14 });
    let mut g = BufWriter::new(File::create(out.join("grid.csv")).unwrap());
    let mut v = BufWriter::new(File::create(out.join("reference.csv")).unwrap());
    writeln!(g, "id,q,k,cost,length,turns,settled,attempts,path").unwrap();
    writeln!(v, "id,k,cost,length,turns,settled,pairs,path").unwrap();
    for c in &cases {
        let vg = Visibility::build(c);
        let reference = vg.solve(0);
        emit(&mut v, &format!("{},0", c.name), &reference, c, false);
        let mut prev_by_q = [f64::INFINITY; 5];
        for k in SIZES {
            let s = vg.solve(k);
            assert!(reference.cost <= s.cost + 1e-9);
            emit(&mut v, &format!("{},{}", c.name, k), &s, c, false);
            let mut prev = f64::INFINITY;
            for (i, q) in SCALES.into_iter().enumerate() {
                let w = grid(c, q, k);
                assert!(
                    s.cost <= w.cost + 1e-9
                        && w.cost <= prev + 1e-9
                        && w.cost <= prev_by_q[i] + 1e-9
                );
                assert_eq!(w.attempts, (w.settled - 1) * k);
                prev_by_q[i] = w.cost;
                prev = w.cost;
                emit(&mut g, &format!("{},{},{}", c.name, q, k), &w, c, true);
            }
        }
    }
    g.flush().unwrap();
    v.flush().unwrap();
    println!(
        "{}: {} grid and {} visibility solves",
        panel,
        cases.len() * 20,
        cases.len() * 5
    );
}
#[cfg(test)]
#[path = "../tests/unit.rs"]
mod tests;
