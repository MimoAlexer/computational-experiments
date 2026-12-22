//! Produce reproducible per-frame measurements. No third-party crates or network.
mod dither;
mod field;
mod spectrum;
use dither::{Mask, Method, MASK_COUNT, METHODS, TILE};
use field::{Case, N, PIPES};
use spectrum::Plan;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

const HEADER:&str="id,group,scene,seed,angle,x,y,mask,jitter,white_key,pipe,method,stage,n,bias,mse,low,mid,high,peak,code_bias,code_mse,fixed32,hann32,peak_kx,peak_ky,parseval_abs,ref_min,ref_max";
const FRAMES: &str = "id,pipe,method,ref_file,code_file,box_file,recode_file";
const BLOCKS:&str="id,blocks,balanced,up_balanced,delta_balanced,delta_other,delta_total,exact_half,even_delta_total";
#[derive(Default)]
struct Logs {
    metrics: String,
    frames: String,
    blocks: String,
}
struct Study {
    root: PathBuf,
    masks: Vec<Mask>,
    large: Plan,
    small: Plan,
}
fn save_f64(path: &Path, a: &[f64]) {
    let bytes: Vec<u8> = a.iter().flat_map(|v| v.to_le_bytes()).collect();
    fs::write(path, bytes).unwrap();
}
fn stats(a: &[f64]) -> (f64, f64) {
    let n = a.len() as f64;
    (
        a.iter().sum::<f64>() / n,
        a.iter().map(|x| x * x).sum::<f64>() / n,
    )
}
fn subtract(a: &[f64], b: &[f64]) -> Vec<f64> {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}
fn as_float(a: &[u8]) -> Vec<f64> {
    a.iter().map(|&q| q as f64).collect()
}
fn decoded(a: &[u8], lut: &[f64; 256]) -> Vec<f64> {
    a.iter().map(|&q| lut[q as usize]).collect()
}

impl Study {
    fn new(root: &Path) -> Self {
        Self {
            root: root.into(),
            masks: (0..MASK_COUNT).map(Mask::build).collect(),
            large: Plan::new(N),
            small: Plan::new(N / 2),
        }
    }
    fn controls(&self) {
        let p = Plan::new(TILE);
        let mut rows = String::from("mask,key,swaps,pattern,eighths,on,low,mid,high,peak\n");
        for (m, mask) in self.masks.iter().enumerate() {
            let mut csv = String::new();
            for r in mask.ranks.chunks_exact(TILE) {
                writeln!(
                    csv,
                    "{}",
                    r.iter().map(usize::to_string).collect::<Vec<_>>().join(",")
                )
                .unwrap();
            }
            fs::write(self.root.join(format!("mask{m}.csv")), csv).unwrap();
            let shuffled = dither::shuffled(mask.key ^ 0x73687566666c6564);
            let bayer: Vec<_> = (0..TILE * TILE)
                .map(|i| dither::bayer(i % TILE, i / TILE) * 64)
                .collect();
            for (name, ranks) in [
                ("blue", &mask.ranks),
                ("shuffle", &shuffled),
                ("bayer", &bayer),
            ] {
                for k in 1..8 {
                    let a: Vec<f64> = ranks
                        .iter()
                        .map(|&r| (r < k * TILE * TILE / 8) as u8 as f64)
                        .collect();
                    let on = a.iter().sum::<f64>() as usize;
                    assert_eq!(on, k * TILE * TILE / 8);
                    let b = p.bands(&a, false);
                    writeln!(
                        rows,
                        "{m},{:016x},{},{name},{k},{on},{:.17e},{:.17e},{:.17e},{:.17e}",
                        mask.key, mask.swaps, b.low, b.mid, b.high, b.peak
                    )
                    .unwrap();
                }
            }
        }
        fs::write(self.root.join("mask_checks.csv"), rows).unwrap();
    }
    fn measure(
        &self,
        log: &mut Logs,
        id: &str,
        stage: &str,
        errors: Vec<f64>,
        code_err: Vec<f64>,
        reference: &[f64],
    ) {
        let (n, plan) = if stage == "native" {
            (N, &self.large)
        } else {
            (N / 2, &self.small)
        };
        let (bias, mse) = stats(&errors);
        let (cb, cm) = stats(&code_err);
        let b = plan.bands(&errors, false);
        let hann = plan.bands(&errors, true).fixed;
        let mismatch = (mse - bias * bias - b.low - b.mid - b.high).abs();
        assert!(mismatch < 2e-10, "Parseval error {mismatch} at {id}");
        let min = reference.iter().copied().fold(f64::INFINITY, f64::min);
        let max = reference.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        writeln!(log.metrics,"{id},{stage},{n},{bias:.17e},{mse:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{cb:.17e},{cm:.17e},{:.17e},{hann:.17e},{},{},{mismatch:.17e},{min:.17e},{max:.17e}",b.low,b.mid,b.high,b.peak,b.fixed,b.kx,b.ky).unwrap();
    }
    fn run(&self, c: Case) -> Logs {
        let mut log = Logs::default();
        let image = c.generate();
        let target = field::mean2(&image, N);
        let tag = c.id();
        let ref_file = format!("frames/{tag}.f64");
        if c.archive() {
            save_f64(&self.root.join(&ref_file), &image);
        }
        let m = c.seed % MASK_COUNT;
        let key = c.white_key();
        for pipe in PIPES {
            let lut = pipe.table();
            let z: Vec<_> = image.iter().map(|&v| pipe.encode(v)).collect();
            let reduced_z: Vec<_> = target.iter().map(|&v| pipe.encode(v)).collect();
            for method in METHODS {
                let id = format!("{tag}_{}_{}", pipe.name(), method.name());
                let fields = format!(
                    "{id},{},{},{},{},{},{},{m},{:.17e},{key:016x},{},{}",
                    c.group,
                    c.scene.name(),
                    c.seed,
                    c.angle,
                    c.offset.0,
                    c.offset.1,
                    c.jitter(),
                    pipe.name(),
                    method.name()
                );
                let codes = render(&z, method, key, &self.masks[m], c.offset);
                let light = decoded(&codes, &lut);
                self.measure(
                    &mut log,
                    &fields,
                    "native",
                    subtract(&light, &image),
                    subtract(&as_float(&codes), &z),
                    &image,
                );
                let reduced = field::mean2(&light, N);
                let (continuous, final_q) = field::encode_reduced(pipe, &reduced, &codes, N);
                self.measure(
                    &mut log,
                    &fields,
                    "box",
                    subtract(&reduced, &target),
                    subtract(&continuous, &reduced_z),
                    &target,
                );
                self.measure(
                    &mut log,
                    &fields,
                    "recode",
                    subtract(&decoded(&final_q, &lut), &target),
                    subtract(&as_float(&final_q), &reduced_z),
                    &target,
                );
                blocks(&mut log, &id, &codes, &continuous, &final_q);
                if c.archive() {
                    let code_file = format!("frames/{id}.u8");
                    let box_file = format!("frames/{id}_box.f64");
                    let recode_file = format!("frames/{id}_recode.u8");
                    fs::write(self.root.join(&code_file), codes).unwrap();
                    save_f64(&self.root.join(&box_file), &reduced);
                    fs::write(self.root.join(&recode_file), final_q).unwrap();
                    writeln!(
                        log.frames,
                        "{id},{},{},{ref_file},{code_file},{box_file},{recode_file}",
                        pipe.name(),
                        method.name()
                    )
                    .unwrap();
                }
            }
        }
        log
    }
}
fn render(z: &[f64], method: Method, key: u64, mask: &Mask, offset: (usize, usize)) -> Vec<u8> {
    z.iter()
        .enumerate()
        .map(|(i, &value)| {
            let t = dither::threshold(method, key, mask, i % N + offset.0, i / N + offset.1);
            dither::quantize(value, t)
        })
        .collect()
}
/// Diagnostic: partition the final code change by a two-and-two split between
/// adjacent codes. All three deltas are averaged over *all* output pixels.
fn blocks(log: &mut Logs, id: &str, q: &[u8], z: &[f64], rounded: &[u8]) {
    let (mut split, mut up, mut ties) = (0, 0, 0);
    let (mut a, mut b, mut even) = (0.0, 0.0, 0.0);
    for (j, &v) in z.iter().enumerate() {
        let i = (j / (N / 2)) * 2 * N + (j % (N / 2)) * 2;
        let mut block = [q[i], q[i + 1], q[i + N], q[i + N + 1]];
        block.sort_unstable();
        let err = rounded[j] as f64 - v;
        if block[0] == block[1] && block[2] == block[3] && block[2] - block[1] == 1 {
            split += 1;
            up += (rounded[j] == block[2]) as usize;
            a += err;
        } else {
            b += err;
        }
        ties += (v.fract() == 0.5) as usize;
        even += v.round_ties_even() - v;
    }
    let count = z.len();
    let n = count as f64;
    writeln!(
        log.blocks,
        "{id},{count},{split},{up},{:.17e},{:.17e},{:.17e},{ties},{:.17e}",
        a / n,
        b / n,
        (a + b) / n,
        even / n
    )
    .unwrap();
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(
        args.len(),
        3,
        "usage: gradient-lab (controls|main|sensitivity|holdout) DIRECTORY"
    );
    let root = Path::new(&args[2]);
    fs::create_dir_all(root.join("frames")).unwrap();
    let study = Study::new(root);
    if args[1] == "controls" {
        study.controls();
        return;
    }
    let cases = field::cases(&args[1]);
    let next = AtomicUsize::new(0);
    let jobs = std::env::var("GRADIENT_JOBS")
        .map_or(2, |s| s.parse::<usize>().expect("integer jobs"))
        .clamp(1, 8);
    let mut results = std::thread::scope(|scope| {
        let threads: Vec<_> = (0..jobs)
            .map(|_| {
                scope.spawn(|| {
                    let mut local = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= cases.len() {
                            break;
                        }
                        if i % 32 == 0 {
                            eprintln!("{}: case {} of {}", args[1], i + 1, cases.len());
                        }
                        local.push((i, study.run(cases[i])));
                    }
                    local
                })
            })
            .collect();
        threads
            .into_iter()
            .flat_map(|t| t.join().unwrap())
            .collect::<Vec<_>>()
    });
    results.sort_unstable_by_key(|v| v.0);
    let mut all = Logs {
        metrics: format!("{HEADER}\n"),
        frames: format!("{FRAMES}\n"),
        blocks: format!("{BLOCKS}\n"),
    };
    for (_, log) in results {
        all.metrics += &log.metrics;
        all.frames += &log.frames;
        all.blocks += &log.blocks;
    }
    fs::write(root.join("metrics.csv"), all.metrics).unwrap();
    fs::write(root.join("frames/manifest.csv"), all.frames).unwrap();
    fs::write(root.join("blocks.csv"), all.blocks).unwrap();
    eprintln!(
        "{} complete: {} cases, {} measurements",
        args[1],
        cases.len(),
        cases.len() * 24
    );
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn balanced_block_accounting() {
        let q: Vec<_> = (0..N * N).map(|i| 100 + (i % 2) as u8).collect();
        let mut l = Logs::default();
        blocks(
            &mut l,
            "fixture",
            &q,
            &vec![100.5; N * N / 4],
            &vec![101; N * N / 4],
        );
        let row: Vec<_> = l.blocks.trim().split(',').collect();
        assert_eq!(row[1..4], ["65536", "65536", "65536"]);
        assert_eq!(row[6].parse::<f64>().unwrap(), 0.5);
        assert_eq!(row[8].parse::<f64>().unwrap(), -0.5);
    }
}
