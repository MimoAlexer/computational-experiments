//! Structural tests where closed forms are available independently of the
//! general lattice oracle. The main sweep contains the rare-endpoint cases.
use crate::csv;
use crate::data::{Distribution as D, Sample, Spec};
use crate::kernels as k;
use crate::study::estimates;
use crate::Result;
use std::io::Write;
use std::path::Path;

const A: f64 = 4503599627370496.0; // 2^52. Consecutive binary64 values here differ by 1.

pub fn witness(n: usize) -> Result<()> {
    if !(2..=65536).contains(&n) {
        return Err("witness n must be 2..65536".into());
    }
    let truth = (n - 1) as f64 / (n as f64).powi(2);
    crate::report(format_args!(
        "A = 2^52. {n} readings. The last is one unit below all the others."
    ))?;
    crate::report(format_args!(
        "Exact population variance = {}/{} (rounded {truth:.17e}). Range bound = 0.25.",
        n - 1,
        (n as u64).pow(2)
    ))?;
    crate::report(format_args!(
        "{:<11} {:<11} {:>6} {:<9} {:>25} {:>16}",
        "majority", "method", "chunk", "tree", "estimate", "ratio (rounded)"
    ))?;
    for (dist, label) in [(D::Rare1, "A+1"), (D::Rare2, "A+2")] {
        let s = Sample::new(Spec {
            n,
            dist,
            seed: 0,
            p: 42,
            scale: 10,
            base_q: 4,
        })?;
        assert_eq!(s.changed, 0);
        assert_eq!(s.stored_num, n as i128 - 1);
        for e in estimates(&s.x, &[1, 2, 4]) {
            if e.chunk > n
                || (e.method == "chan_shift" && e.tree != "balanced")
                || (e.chunk > 1 && e.tree != "balanced")
            {
                continue;
            }
            crate::report(format_args!(
                "{:<11} {:<11} {:>6} {:<9} {:>25.16e} {:>16.8e}",
                label,
                e.method,
                e.chunk,
                e.tree,
                e.value,
                e.value / truth
            ))?;
        }
    }
    Ok(())
}

fn balanced(x: &[f64], c: usize, origin: f64) -> k::State {
    k::balanced_in_place(&mut k::leaves(x, c, origin))
}

/// Two translations of every binary word of lengths 2, 4, 8, 16.
/// Mask bit i is the upper endpoint indicator of reading i (zero based).
pub fn enumerate(dir: &Path) -> Result<()> {
    let mut out = csv(
        &dir.join("patterns.csv"),
        "n,translation,mask,odd,odd_second,mean_bits,single_bits,pair_bits,shared_bits",
    )?;
    let mut count = 0;
    let mut impossible = 0;
    for n in [2usize, 4, 8, 16] {
        for shift in [0usize, 1] {
            let mut x = vec![0.0; n];
            for mask in 0..(1usize << n) {
                let mut odd = 0;
                let mut second = 0;
                for (i, v) in x.iter_mut().enumerate() {
                    let t = shift + ((mask >> i) & 1);
                    *v = A + t as f64;
                    odd += t & 1;
                    if i % 2 == 1 {
                        second += t & 1;
                    }
                }
                let single = balanced(&x, 1, 0.0);
                let pair = balanced(&x, 2, 0.0);
                let shared = balanced(&x, 1, x[0]);
                let mixed = odd > 0 && odd < n;
                let expected_mean = if mixed { A + 2.0 * shift as f64 } else { x[0] };
                let truth = (odd * (n - odd)) as f64 / (n * n) as f64;
                assert_eq!(single.mean, expected_mean);
                assert_eq!(single.m2, if mixed { odd as f64 / 2.0 } else { 0.0 });
                assert_eq!(pair.m2, if mixed { second as f64 } else { 0.0 });
                assert_eq!(shared.variance(), truth);
                impossible += usize::from(single.variance() > 0.25);
                writeln!(
                    out,
                    "{n},{shift},{mask},{odd},{second},{:016x},{:016x},{:016x},{:016x}",
                    single.mean.to_bits(),
                    single.variance().to_bits(),
                    pair.variance().to_bits(),
                    shared.variance().to_bits()
                )?;
                count += 1;
            }
        }
    }
    out.flush()?;
    crate::report(format_args!("{count} patterns passed both leaf identities and the shared-origin check. {impossible} singleton estimates above the bound."))?;
    Ok(())
}

/// One exceptional endpoint B +/- gap. Stay in a single binade.
/// For n <= gap the rare displacement continually halves without a tie.
/// For n >= 2*gap the first midpoint tie decides every subsequent join.
pub fn wider(dir: &Path) -> Result<()> {
    let mut out = csv(
        &dir.join("gaps.csv"),
        "n,majority_tick,direction,gap,true_num,predicted_m2,measured_bits,shared_bits",
    )?;
    let mut count = 0;
    for exp in 1..=16 {
        let n = 1usize << exp;
        let nf = n as f64;
        for maj in [2048usize, 2049] {
            for direction in [-1, 1] {
                let b = A + maj as f64;
                let mut x = vec![b; n];
                for r in 0..=10 {
                    let gap = 1usize << r;
                    let d = gap as f64;
                    x[n - 1] = b + direction as f64 * d;
                    let truth_num = (n as u64 - 1) * (gap as u64).pow(2);
                    let m2 = if n <= gap {
                        d * d * (1.0 - 1.0 / nf)
                    } else if maj % 2 == 0 {
                        d * d - d / 2.0
                    } else {
                        d * d - 1.5 * d + nf / 2.0
                    };
                    let actual = balanced(&x, 1, 0.0);
                    let shared = balanced(&x, 1, x[0]);
                    assert_eq!(actual.m2, m2);
                    assert_eq!(shared.variance(), truth_num as f64 / (nf * nf));
                    writeln!(
                        out,
                        "{n},{maj},{direction},{gap},{truth_num},{m2:.17e},{:016x},{:016x}",
                        actual.variance().to_bits(),
                        shared.variance().to_bits()
                    )?;
                    count += 1;
                }
            }
        }
    }
    out.flush()?;
    crate::report(format_args!("{count} power-of-two gap predictions passed"))?;
    Ok(())
}
