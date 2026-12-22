//! Exploratory factorial diagnostic. Build with rustc, as described in run.sh.
// The common modules also contain production-only helpers.
#![allow(dead_code)]
mod dither;
mod field;
mod spectrum;
use dither::{mix, quantize, threshold, Mask, Method, MASK_COUNT};
use field::{cases, encode_reduced, mean2, Case, Scene, N, PIPES};
use spectrum::Plan;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

fn quantized(input: &[f64], side: usize, method: Method, key: u64, mask: &Mask) -> Vec<u8> {
    input
        .iter()
        .enumerate()
        .map(|(i, &v)| quantize(v, threshold(method, key, mask, i % side, i / side)))
        .collect()
}
fn examine(c: Case, masks: &[Mask], p: &Plan, writer: &mut BufWriter<File>) {
    let image = c.generate();
    let target = mean2(&image, N);
    let first_mask = &masks[c.seed % MASK_COUNT];
    let fresh_mask = &masks[(c.seed + 1) % MASK_COUNT];
    let last_key = mix(c.white_key() ^ 0x66726573685f3278);
    for pipe in PIPES {
        let codes: Vec<_> = image.iter().map(|&u| pipe.encode(u)).collect();
        let z: Vec<_> = target.iter().map(|&u| pipe.encode(u)).collect();
        let lut = pipe.table();
        for start in ["white", "blue", "defer"] {
            let box_codes = if start == "defer" {
                z.clone()
            } else {
                let m = if start == "white" {
                    Method::White
                } else {
                    Method::Blue
                };
                let q = quantized(&codes, N, m, c.white_key(), first_mask);
                let light: Vec<_> = q.iter().map(|&k| lut[k as usize]).collect();
                encode_reduced(pipe, &mean2(&light, N), &q, N).0
            };
            for finish in ["half_up", "even", "fresh_white", "fresh_blue"] {
                let q = match finish {
                    "half_up" => box_codes.iter().map(|&v| quantize(v, 0.5)).collect(),
                    "even" => box_codes
                        .iter()
                        .map(|v| v.round_ties_even() as u8)
                        .collect(),
                    "fresh_white" => {
                        quantized(&box_codes, N / 2, Method::White, last_key, fresh_mask)
                    }
                    "fresh_blue" => {
                        quantized(&box_codes, N / 2, Method::Blue, last_key, fresh_mask)
                    }
                    _ => unreachable!(),
                };
                let errors: Vec<_> = q
                    .iter()
                    .zip(&target)
                    .map(|(&k, u)| lut[k as usize] - u)
                    .collect();
                let count = target.len() as f64;
                let bias = errors.iter().sum::<f64>() / count;
                let cb = q.iter().zip(&z).map(|(&k, x)| k as f64 - x).sum::<f64>() / count;
                let mse = errors.iter().map(|v| v * v).sum::<f64>() / count;
                let b = p.bands(&errors, false);
                assert!((bias * bias + b.low + b.mid + b.high - mse).abs() < 2e-10);
                writeln!(writer,"{},{},{},{},{},{start},{finish},{bias:.17e},{cb:.17e},{mse:.17e},{:.17e},{:.17e},{:.17e}",c.id(),c.scene.name(),c.seed,c.angle,pipe.name(),b.low,b.fixed,b.high).unwrap();
            }
        }
    }
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert!(args.len() == 3 && matches!(args[1].as_str(), "main" | "holdout"));
    let masks: Vec<_> = (0..MASK_COUNT).map(Mask::build).collect();
    let p = Plan::new(N / 2);
    let mut out = BufWriter::new(File::create(Path::new(&args[2]).join("followup.csv")).unwrap());
    writeln!(
        out,
        "case,scene,seed,angle,pipe,start,finish,bias,code_bias,mse,fixed16,fixed32,high"
    )
    .unwrap();
    for c in cases(&args[1])
        .into_iter()
        .filter(|c| c.scene != Scene::Steep)
    {
        examine(c, &masks, &p, &mut out);
    }
    out.flush().unwrap();
}
