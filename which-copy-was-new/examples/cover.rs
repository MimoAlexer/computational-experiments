//! A square, wordless plot of the 64-line stress case. No input images.
//! Render the actual match edges as curved bands. The vertical scale bends
//! in the interior but the endpoints retain the recorded line positions.
//! Emits 8-bit grayscale PGM for lossless conversion to PNG.
use same_line::{
    diff::{myers, patience, Op},
    source::File,
};
use std::{
    env, fs,
    io::{self, Write},
};

fn edges(patch: &[Op]) -> Vec<(usize, usize)> {
    let (mut i, mut j) = (0, 0);
    let mut out = Vec::new();
    for &op in patch {
        match op {
            Op::Keep => {
                out.push((i, j));
                i += 1;
                j += 1;
            }
            Op::Drop => i += 1,
            Op::Add(_) => j += 1,
        }
    }
    out
}

fn smooth(t: f64) -> f64 {
    let c = t.clamp(0.0, 1.0);
    c * c * (3.0 - 2.0 * c)
}
fn sq(x: f64) -> f64 {
    x * x
}
fn noise(x: usize, y: usize) -> f64 {
    let mut z = (x + 4096 * y) as u32;
    z ^= z >> 16;
    z = z.wrapping_mul(0x7feb352d);
    z ^= z >> 15;
    z = z.wrapping_mul(0x846ca68b);
    z ^= z >> 16;
    z as f64 / (u32::MAX as f64) - 0.5
}
const SIZE: usize = 2048;
fn main() -> io::Result<()> {
    let out = env::args().nth(1).expect("choose a .pgm output path");
    let f = File::draw(3, 615);
    let z = f
        .histories()
        .into_iter()
        .find(|c| c.arm == "retype")
        .unwrap();
    let common = edges(&myers(&f.old, &z.new));
    let pins = edges(&patience(&f.old, &z.new));
    let extra: Vec<_> = pins
        .iter()
        .filter(|e| !common.contains(e))
        .copied()
        .collect();
    assert_eq!(common.len(), 63);
    assert_eq!(pins.len(), 12);
    assert_eq!(extra, [(56, 4), (57, 19)]);
    let n = SIZE as f64;
    let mut img = vec![0u8; SIZE * SIZE];
    let pi = std::f64::consts::PI;
    // For each column use a full-footprint estimate at the line boundaries.
    for x in 0..SIZE {
        let u = (x as f64 + 0.5) / n;
        let arch = sq((pi * u).sin());
        let mut col = vec![10.0; SIZE];
        for &(from, to) in &common {
            let k = (from as f64 + 0.5) / 64.;
            let v = k + (to as f64 - from as f64) / 64. * smooth((u - 0.22) / 0.56);
            let phase = 2. * pi * (u * 0.83 + 0.62 * v);
            let y = v + arch * (0.135 * phase.sin() + 0.035 * (4. * pi * u).cos());
            let tilt = 1.0 + arch * 0.135 * 2. * pi * 0.62 * phase.cos();
            let light = 0.5 + 0.5 * (2. * pi * (0.88 * u + 0.69 * v - 0.06)).cos();
            let gleam = (-sq((u - 0.29 - 0.27 * v) / 0.21)).exp();
            let surface = 47. + 123. * light + 48. * gleam;
            let w = 0.011 * tilt * (0.81 + 0.19 * (phase + 2. * u).sin()) * n;
            let cy = y * n;
            let top = ((cy - w / 2. - 1.).floor().max(0.0)) as usize;
            let bottom = ((cy + w / 2. + 1.).ceil().min(n)) as usize;
            for (j, gray) in col.iter_mut().enumerate().take(bottom).skip(top) {
                let d = (j as f64 + 0.5 - cy) / w;
                let ink = (0.5 + w * (0.5 - d.abs())).clamp(0., 1.);
                let stripe = surface * (0.80 - 0.32 * d + 0.27 * (-sq((d + 0.39) / 0.11)).exp());
                *gray = *gray * (1. - ink) + stripe * ink;
            }
        }
        // Two pale paths retained only by patience cross the optimal matching.
        // Their contrasting brightness picks out the globally unique marker.
        for &(from, to) in extra.iter().rev() {
            let main = from == 56;
            let travel = if main { 0.62 } else { 0.76 };
            let start = if main { 0.19 } else { 0.13 };
            let h = ((u - start) / travel).clamp(0., 1.);
            let a = (from as f64 + 0.5) / 64.;
            let b = (to as f64 + 0.5) / 64.;
            let y = (a + (b - a) * smooth(h)) * n;
            let slope = (b - a) * 6. * h * (1. - h) / travel;
            let scale = (1. + sq(slope)).sqrt();
            let width = n
                * (if main {
                    0.009 + 0.019 * arch
                } else {
                    0.004 + 0.005 * arch
                });
            for (j, gray) in col.iter_mut().enumerate() {
                let dist = (j as f64 + 0.5 - y) / scale;
                let d = dist / width;
                let shadow = (-sq((d - 0.44) / 1.27)).exp();
                let whiteness = if main {
                    245. + 14. * (-sq((d + 0.40) / 0.12)).exp() - 24. * (d + 0.5)
                } else {
                    110. - 48. * d
                };
                let alpha = (0.5 + width * (0.5 - d.abs())).clamp(0., 1.);
                *gray = *gray * (1. - 0.83 * shadow) * (1. - alpha) + whiteness * alpha;
            }
        }
        for (j, &v) in col.iter().enumerate() {
            img[j * SIZE + x] = (v + noise(x, j) * 6.).round().clamp(0., 255.) as u8;
        }
    }
    let mut w = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out)?;
    write!(w, "P5\n{SIZE} {SIZE}\n255\n")?;
    w.write_all(&img)?;
    Ok(())
}
