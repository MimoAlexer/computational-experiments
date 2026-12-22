//! Monte Carlo diagnostic against independently checked tiny-grid laws.
use crate::exact::{laws, masks, ZERO};
use crate::grid::Grid;
use crate::rng::{seed, Rng};
use crate::sample::METHODS;
use crate::{writer, TINY};
use std::io::{self, Write};
use std::path::Path;

pub const DRAWS: usize = 250_000;
pub fn write(dir: &Path) -> io::Result<()> {
    let mut table = writer(dir, "frequencies.csv")?;
    let mut summary = writer(dir, "sampler_audit.csv")?;
    writeln!(
        table,
        "w,h,method,mask,num,den,draws,count,empirical,abs_error,bound,flag"
    )?;
    writeln!(summary,"w,h,method,draws,observed_support,exact_support,tv_to_exact,max_abs_error,max_error_over_bound,impossible_draws,flags")?;
    let comparisons: usize = TINY
        .iter()
        .map(|&(w, h)| masks(&Grid::new(w, h)).len() * METHODS.len())
        .sum();
    let l = (2.0 * comparisons as f64 / 0.01).ln();
    let mut failed = 0;
    for (gi, (w, h)) in TINY.into_iter().enumerate() {
        let g = Grid::new(w, h);
        let (valid, all) = laws(&g);
        let mut counts = vec![vec![0usize; 1 << g.edges.len()]; METHODS.len()];
        for i in 0..DRAWS {
            let root = Rng::new(seed(1, gi, 0, i, 1)).below(g.n);
            for (j, m) in METHODS.into_iter().enumerate() {
                let t = m.generate(&g, root, seed(1, gi, 0, i, m.tag()));
                let mask = t.tiny_mask(&g);
                assert_eq!(t.edges(), g.n - 1);
                // Membership certifies n-1 distinct, legal, connected edges.
                assert!(valid.binary_search(&mask).is_ok());
                counts[j][mask] += 1;
            }
        }
        for ((m, law), c) in METHODS.into_iter().zip(all).zip(counts) {
            let (mut observed, mut support, mut impossible, mut flags) = (0, 0, 0, 0);
            let (mut tv, mut max_error, mut max_ratio) = (0_f64, 0_f64, 0_f64);
            assert_eq!(c.iter().sum::<usize>(), DRAWS);
            for &mask in &valid {
                let q = law[mask];
                let p = q.f();
                let count = c[mask];
                let n = DRAWS as f64;
                let empirical = count as f64 / n;
                let error = (empirical - p).abs();
                let bound = (2. * p * (1. - p) * l / n).sqrt() + 2. * l / (3. * n);
                let flag = (q == ZERO && count != 0) || error > bound;
                observed += usize::from(count != 0);
                support += usize::from(q != ZERO);
                if q == ZERO {
                    impossible += count;
                }
                flags += usize::from(flag);
                tv += 0.5 * error;
                max_error = max_error.max(error);
                max_ratio = max_ratio.max(error / bound);
                writeln!(table,"{w},{h},{},{mask},{},{},{DRAWS},{count},{empirical:.12},{error:.12},{bound:.12},{}",m.name(),q.0,q.1,u8::from(flag))?;
            }
            writeln!(summary,"{w},{h},{},{DRAWS},{observed},{support},{tv:.12},{max_error:.12},{max_ratio:.12},{impossible},{flags}",m.name())?;
            failed += flags;
            println!("{w}x{h} {:13} empirical TV {tv:.6}, worst fraction of bound {max_ratio:.3}, {flags} flags",m.name());
        }
    }
    table.flush()?;
    summary.flush()?;
    if failed != 0 {
        return Err(io::Error::other(
            "Tiny sampler flags. Inspect diagnostic CSVs before continuing.",
        ));
    }
    println!(
        "PASS: {} draws checked against {comparisons} probabilities",
        DRAWS * METHODS.len() * TINY.len()
    );
    Ok(())
}
