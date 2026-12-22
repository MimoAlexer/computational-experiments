//! Descriptive benchmark only. Never included in deterministic checksums
//! of a replay. All methods see the same hot, pre-generated input.
use crate::csv;
use crate::data::{Distribution, Sample, Spec};
use crate::kernels as k;
use crate::Result;
use std::hint::black_box;
use std::io::Write;
use std::path::Path;
use std::time::Instant;

const METHODS: [&str; 7] = [
    "raw",
    "two_pass",
    "corrected",
    "welford",
    "shifted",
    "chan",
    "chan_shift",
];
const CHUNK: usize = 64;
const N: usize = 65536;
const REPS: usize = 128;

#[inline(never)]
fn evaluate(i: usize, x: &[f64], work: &mut [k::State]) -> f64 {
    match i {
        0 => k::raw(x),
        1 => k::two_pass::<false>(x),
        2 => k::two_pass::<true>(x),
        3 => k::welford(x, 0.0).variance(),
        4 => k::welford(x, x[0]).variance(),
        5 | 6 => {
            let origin = if i == 6 { x[0] } else { 0.0 };
            for (dest, block) in work.iter_mut().zip(x.chunks(CHUNK)) {
                *dest = k::welford(block, origin);
            }
            k::balanced_in_place(work).variance()
        }
        _ => unreachable!(),
    }
}

fn batch(i: usize, x: &[f64], work: &mut [k::State], reps: usize) -> (u128, u64) {
    let start = Instant::now();
    let mut answer = 0.0;
    for _ in 0..reps {
        answer = black_box(evaluate(i, black_box(x), black_box(&mut *work)));
    }
    (start.elapsed().as_nanos(), answer.to_bits())
}

pub fn bench(path: &Path) -> Result<()> {
    if cfg!(debug_assertions) {
        return Err("bench requires --release".into());
    }
    let sample = Sample::new(Spec {
        dist: Distribution::Uniform,
        n: N,
        p: 38,
        seed: 10001,
        scale: 0,
        base_q: 6,
    })?;
    let x = &sample.x;
    let mut work = vec![k::State::default(); N.div_ceil(CHUNK)];
    let mut out = csv(
        path,
        "round,position,method,n,repetitions,chunk,elapsed_ns,answer_bits",
    )?;
    let mut reference = [0u64; 7];
    for (i, bits) in reference.iter_mut().enumerate() {
        *bits = batch(i, x, &mut work, 16).1;
    }
    for round in 0..21 {
        for pos in 0..METHODS.len() {
            let i = (pos + 3 * round) % METHODS.len();
            let (elapsed, bits) = batch(i, x, &mut work, REPS);
            assert_eq!(bits, reference[i]);
            let chunk = if i >= 5 { CHUNK } else { 0 };
            writeln!(
                out,
                "{round},{pos},{},{N},{REPS},{chunk},{elapsed},{bits:016x}",
                METHODS[i]
            )?;
        }
    }
    out.flush()?;
    crate::report(format_args!(
        "21 rotated rounds written. Apply the dispersion rule before interpreting timings."
    ))?;
    Ok(())
}
