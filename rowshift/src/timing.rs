//! Randomized paired quartets. Raw pilot records never enter the analysis.
use crate::grid::{native_jobs, Job, KEY};
use crate::transpose::Pair;
use std::fs::{File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::time::Instant;

const SEEDS: [u64; 2] = [0x5aadadde47b1d009, 0x854fb9cb4dee315b];
const ROUNDS: usize = 41;
const TARGET_NS: u64 = 2_000_000;

struct Rng(u64);
impl Rng {
    // SplitMix64, deterministic across builds. Use rejection for bounded draws.
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        assert!(n > 0);
        let n = n as u64;
        let skip = n.wrapping_neg() % n;
        loop {
            let x = self.next();
            if x >= skip {
                return (x % n) as usize;
            }
        }
    }
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            v.swap(i, self.below(i + 1));
        }
    }
    fn orders(&mut self) -> [bool; ROUNDS] {
        let mut first = [false; ROUNDS];
        first[..ROUNDS / 2 + self.below(2)].fill(true);
        self.shuffle(&mut first);
        first
    }
}

struct Trial {
    j: Job,
    mem: Pair,
    reps: usize,
    first: [bool; ROUNDS],
}
impl Trial {
    fn once(&mut self, candidate: bool) -> u64 {
        let l = self.j.layout(if candidate { self.j.p } else { 0 });
        self.mem.batch(l, self.j.scan, self.reps)
    }
    fn pilot(&mut self, id: usize, slot: usize, idx: usize, w: &mut impl Write) -> io::Result<()> {
        let key = self.j.key();
        loop {
            let mut fastest = u64::MAX;
            for rep in 1..=3 {
                for b in [false, true] {
                    let ns = self.once(b);
                    fastest = fastest.min(ns);
                    writeln!(
                        w,
                        "{id},{slot},{idx},{key},{},{rep},{},{ns}",
                        self.reps, b as u8
                    )?;
                }
            }
            if fastest >= TARGET_NS {
                return Ok(());
            }
            self.reps *= 2;
            assert!(self.reps <= 1 << 20, "calibration failed");
        }
    }
}
fn create(path: &Path) -> io::Result<BufWriter<File>> {
    let f = OpenOptions::new().write(true).create_new(true).open(path)?;
    Ok(BufWriter::new(f))
}
pub fn session(id: usize, dir: &Path) -> io::Result<()> {
    assert!(id == 1 || id == 2);
    let seed = SEEDS[id - 1];
    let mut rng = Rng(seed);
    let mut pilot = create(&dir.join(format!("pilot-{id}.csv")))?;
    let mut raw = create(&dir.join(format!("timing-{id}.csv")))?;
    writeln!(
        pilot,
        "session,slot,case_id,{KEY},reps,pilot_rep,candidate,ns"
    )?;
    writeln!(raw,"session,round,slot,case_id,{KEY},sequence,position,candidate,reps,ns,batch_start_ns,a_mod_1024,b_mod_1024")?;
    let mut trials: Vec<Trial> = native_jobs()
        .into_iter()
        .map(|j| Trial {
            j,
            mem: Pair::new(j.layout(j.p)),
            reps: 1,
            first: rng.orders(),
        })
        .collect();
    let mut indices: Vec<_> = (0..trials.len()).collect();
    let start = Instant::now();
    eprintln!(
        "Native session {id}, seed 0x{seed:016x}, {} cases. Calibrating.",
        trials.len()
    );
    rng.shuffle(&mut indices);
    for (slot, &idx) in indices.iter().enumerate() {
        trials[idx].pilot(id, slot + 1, idx + 1, &mut pilot)?;
    }
    pilot.flush()?;
    eprintln!(
        "Calibration done after {:.1} s.",
        start.elapsed().as_secs_f64()
    );
    for r in 1..=ROUNDS {
        rng.shuffle(&mut indices);
        for (slot, &idx) in indices.iter().enumerate() {
            let trial = &mut trials[idx];
            let key = trial.j.key();
            let (a, b) = trial.mem.offsets();
            let seq = if trial.first[r - 1] { "BAAB" } else { "ABBA" };
            for (position, arm) in seq.bytes().enumerate() {
                let candidate = arm == b'B';
                let stamp = start.elapsed().as_nanos();
                let ns = trial.once(candidate);
                assert!(ns > 0);
                writeln!(
                    raw,
                    "{id},{r},{},{},{key},{seq},{},{},{},{ns},{stamp},{a},{b}",
                    slot + 1,
                    idx + 1,
                    position + 1,
                    candidate as u8,
                    trial.reps
                )?;
            }
        }
        raw.flush()?;
        if r == 1 || r % 5 == 0 || r == ROUNDS {
            eprintln!(
                "Session {id}, round {r}/{ROUNDS}, elapsed {:.1} s.",
                start.elapsed().as_secs_f64()
            );
        }
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reproducible_balanced_orders() {
        let mut a = Rng(SEEDS[0]);
        let mut b = Rng(SEEDS[0]);
        let mut c = Rng(SEEDS[1]);
        for _ in 0..144 {
            let o = a.orders();
            assert_eq!(o, b.orders());
            assert_ne!(o, c.orders());
            assert!((20..=21).contains(&o.iter().filter(|&&x| x).count()));
        }
    }
}
