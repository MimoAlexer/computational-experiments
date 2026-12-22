//! Fixed stream design, synthetic files and ID-preserving edits.
//! IDs are unique within a document, scoped by (family, replicate).
use std::collections::BTreeSet;

pub const ROOT: u64 = 0x7361_6d65_6c69_6e65;
pub const N: usize = 64;
pub const REPS: usize = 1024;
pub const SYMBOLS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.!?";
pub const FAMILIES: [&str; 7] = [
    "unique", "iid2", "iid4", "iid16", "iid64", "ribbons", "echoes",
];

fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

struct Random(u64);
impl Random {
    fn fork(f: usize, rep: usize, arm: usize) -> Self {
        assert!(f < FAMILIES.len() && rep < REPS && arm < 256);
        Self(mix(ROOT
            ^ ((f as u64) << 32)
            ^ ((rep as u64) << 8)
            ^ arm as u64))
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        mix(self.0)
    }
    fn pick(&mut self, k: usize) -> usize {
        assert!(k > 0);
        let k = k as u64;
        let threshold = k.wrapping_neg() % k;
        loop {
            let x = self.next();
            if x >= threshold {
                return (x % k) as usize;
            }
        }
    }
    fn other(&mut self, k: usize, exclude: u16) -> u16 {
        assert!((exclude as usize) < k);
        let x = self.pick(k - 1) as u16;
        x + u16::from(x >= exclude)
    }
    fn apart(&mut self) -> (usize, usize) {
        loop {
            let (i, j) = (self.pick(N), self.pick(N));
            if i.abs_diff(j) >= 2 {
                return (i, j);
            }
        }
    }
}
fn alphabet(f: usize) -> usize {
    [64, 2, 4, 16, 64, 4, 8][f]
}

fn draw_file(f: usize, rng: &mut Random) -> Vec<u16> {
    let k = alphabet(f);
    match f {
        0 => {
            let mut a: Vec<_> = (0..N as u16).collect();
            for i in (1..N).rev() {
                a.swap(i, rng.pick(i + 1));
            }
            a
        }
        1..=4 => (0..N).map(|_| rng.pick(k) as u16).collect(),
        5 => {
            let mut a = Vec::with_capacity(N);
            while a.len() < N {
                let value = match a.last() {
                    Some(&v) => rng.other(k, v),
                    None => rng.pick(k) as u16,
                };
                let width = 1 << rng.pick(4);
                a.resize((a.len() + width).min(N), value);
            }
            a
        }
        6 => {
            let source: Vec<_> = (0..32).map(|_| rng.pick(k) as u16).collect();
            [0, 1, 0, 2, 1, 3, 0, 3]
                .iter()
                .flat_map(|&q| source[8 * q..8 * q + 8].iter().copied())
                .collect()
        }
        _ => unreachable!(),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Line {
    id: u16,
    value: u16,
}

#[derive(Debug)]
pub struct Trial {
    pub arm: &'static str,
    pub new: Vec<u16>,
    pub truth_old: Vec<usize>,
    pub truth_new: Vec<usize>,
    pub source: Option<usize>,
}

#[derive(Debug)]
pub struct File {
    pub family: usize,
    pub rep: usize,
    pub seed: u64,
    pub old: Vec<u16>,
    lines: Vec<Line>,
}

pub fn encode(x: &[u16]) -> String {
    x.iter().map(|&i| SYMBOLS[i as usize] as char).collect()
}

pub fn run(a: &[u16], at: usize) -> (usize, usize) {
    let (mut lo, mut hi) = (at, at + 1);
    while lo > 0 && a[lo - 1] == a[at] {
        lo -= 1;
    }
    while hi < a.len() && a[hi] == a[at] {
        hi += 1;
    }
    (lo, hi)
}
pub fn widths(x: &[u16]) -> Vec<usize> {
    let mut widths = Vec::new();
    let mut i = 0;
    while i < x.len() {
        let (_, hi) = run(x, i);
        widths.push(hi - i);
        i = hi;
    }
    widths
}

impl File {
    pub fn draw(family: usize, rep: usize) -> Self {
        let mut rng = Random::fork(family, rep, 0);
        let seed = rng.0;
        let old = loop {
            let a = draw_file(family, &mut rng);
            assert_eq!(a.len(), N);
            if a.windows(2).any(|p| p[0] != p[1]) {
                break a;
            }
        };
        let lines = old
            .iter()
            .enumerate()
            .map(|(i, &value)| Line {
                id: 1000 + i as u16,
                value,
            })
            .collect();
        Self {
            family,
            rep,
            seed,
            old,
            lines,
        }
    }

    // Recover labels from IDs *after* editing. The surviving lines must keep
    // their IDs, visible values and order. The algorithms only receive values.
    fn trial(&self, arm: &'static str, z: Vec<Line>, source: Option<usize>) -> Trial {
        let old_ids: BTreeSet<_> = self.lines.iter().map(|l| l.id).collect();
        let new_ids: BTreeSet<_> = z.iter().map(|l| l.id).collect();
        assert_eq!(old_ids.len(), self.lines.len());
        assert_eq!(new_ids.len(), z.len());
        let surviving_old = self.lines.iter().filter(|l| new_ids.contains(&l.id));
        let surviving_new = z.iter().filter(|l| old_ids.contains(&l.id));
        assert!(surviving_old.eq(surviving_new));
        let truth_old = self
            .lines
            .iter()
            .enumerate()
            .filter_map(|(i, l)| (!new_ids.contains(&l.id)).then_some(i))
            .collect();
        let truth_new = z
            .iter()
            .enumerate()
            .filter_map(|(j, l)| (!old_ids.contains(&l.id)).then_some(j))
            .collect();
        Trial {
            arm,
            new: z.iter().map(|l| l.value).collect(),
            truth_old,
            truth_new,
            source,
        }
    }

    pub fn histories(&self) -> Vec<Trial> {
        let rng = |arm| Random::fork(self.family, self.rep, arm);
        let mut ts = Vec::new();
        let fresh = |slot: u16, value| Line {
            id: 2000 + slot,
            value,
        };
        let mut z = self.lines.clone();
        z.remove(rng(1).pick(N));
        ts.push(self.trial("delete", z, None));

        if self.family == 0 {
            let mut z = self.lines.clone();
            z.insert(rng(2).pick(N + 1), fresh(0, 64));
            ts.push(self.trial("insert", z, None));
        } else {
            let source = rng(2).pick(N);
            let (lo, hi) = run(&self.old, source);
            for (arm, at) in [
                ("adjacent", source + rng(3).pick(2)),
                ("flat", lo + rng(4).pick(hi - lo + 1)),
                ("edge", if rng(5).pick(2) == 0 { lo } else { hi }),
            ] {
                let mut z = self.lines.clone();
                z.insert(at, fresh(0, self.old[source]));
                ts.push(self.trial(arm, z, Some(source)));
            }
            assert!(ts[1].new == ts[2].new && ts[2].new == ts[3].new);
        }

        let mut z = self.lines.clone();
        z[rng(6).pick(N)] = fresh(0, 64);
        ts.push(self.trial("fresh", z, None));

        let mut z = self.lines.clone();
        let mut pair_rng = rng(7);
        let (i, j) = pair_rng.apart();
        let (i, j) = (i.min(j), i.max(j));
        if self.family == 0 {
            z[i] = fresh(0, 64);
            z[j] = fresh(1, 65);
            ts.push(self.trial("two_fresh", z, None));
            return ts;
        }
        let k = alphabet(self.family);
        z[i] = fresh(0, pair_rng.other(k, self.old[i]));
        z[j] = fresh(1, pair_rng.other(k, self.old[j]));
        ts.push(self.trial("two", z, None));

        let mut z = self.lines.clone();
        let boundaries: Vec<_> = (0..N - 1)
            .filter(|&i| self.old[i] != self.old[i + 1])
            .collect();
        let i = boundaries[rng(8).pick(boundaries.len())];
        z[i] = fresh(0, self.old[i + 1]);
        z[i + 1] = fresh(1, self.old[i]);
        ts.push(self.trial("swap", z, None));

        let mut z = self.lines.clone();
        let (from, to) = rng(9).apart();
        let v = z.remove(from).value;
        z.insert(to, fresh(0, v));
        ts.push(self.trial("retype", z, None));
        ts
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn known_splitmix_output() {
        let mut stream = Random(0);
        assert_eq!(stream.next(), 0xe220_a839_7b1d_cdaf);
        assert_eq!(stream.next(), 0x6e78_9e6a_a1b9_65f4);
    }
    #[test]
    fn generator_invariants() {
        for family in 0..=4 {
            let file = File::draw(family, 17);
            assert_eq!(file.old, File::draw(family, 17).old);
            let cases = file.histories();
            assert_eq!(cases.len(), if family == 0 { 4 } else { 8 });
            for c in cases {
                let (old_n, new_n) = match c.arm {
                    "delete" => (1, 0),
                    "insert" | "adjacent" | "flat" | "edge" => (0, 1),
                    "two" | "swap" | "two_fresh" => (2, 2),
                    "retype" | "fresh" => (1, 1),
                    _ => unreachable!(),
                };
                assert_eq!((c.truth_old.len(), c.truth_new.len()), (old_n, new_n));
            }
        }
    }
}
