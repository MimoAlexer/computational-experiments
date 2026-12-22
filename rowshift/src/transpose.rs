//! Common address order, native kernel, and an independent logical result check.
use std::hint::black_box;
use std::time::Instant;

pub const LINE_WORDS: usize = 16;
pub const B_BASE: usize = 1 << 20;
const GUARD: u32 = u32::MAX;
const PAGE_WORDS: usize = 1024;
const MARGIN: usize = 32;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Scan {
    pub row: bool,
    pub tile: usize,
}
impl Scan {
    pub fn order(self) -> &'static str {
        if self.row {
            "row"
        } else {
            "col"
        }
    }
    // Both traversals use the same outer block order. Tile zero is unblocked.
    #[inline(always)]
    pub fn visit(self, layout: Layout, mut cell: impl FnMut(usize, usize)) {
        let Layout {
            rows: r, cols: c, ..
        } = layout;
        if self.tile == 0 {
            if self.row {
                for i in 0..r {
                    for j in 0..c {
                        cell(i, j);
                    }
                }
            } else {
                for j in 0..c {
                    for i in 0..r {
                        cell(i, j);
                    }
                }
            }
        } else {
            let t = self.tile;
            for bi in (0..r).step_by(t) {
                for bj in (0..c).step_by(t) {
                    let iend = (bi + t).min(r);
                    let jend = (bj + t).min(c);
                    if self.row {
                        for i in bi..iend {
                            for j in bj..jend {
                                cell(i, j);
                            }
                        }
                    } else {
                        for j in bj..jend {
                            for i in bi..iend {
                                cell(i, j);
                            }
                        }
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Layout {
    pub rows: usize,
    pub cols: usize,
    pub pa: usize,
    pub pb: usize,
    pub phase: usize,
}
impl Layout {
    pub fn a_len(self) -> usize {
        self.rows * (self.cols + self.pa)
    }
    pub fn b_len(self) -> usize {
        self.cols * (self.rows + self.pb)
    }
    pub fn count(self) -> usize {
        self.rows * self.cols
    }
}

#[inline(never)]
fn transpose(a: &[u32], b: &mut [u32], l: Layout, s: Scan) {
    s.visit(l, |i, j| {
        b[j * (l.rows + l.pb) + i] = a[i * (l.cols + l.pa) + j]
    });
}

// Distinct words, independent of padding, schedule and alignment.
fn value(index: usize) -> u32 {
    (index as u32).wrapping_mul(0x9e3779b1).rotate_left(7)
}
fn aligned_start(v: &[u32]) -> usize {
    let addr = v.as_ptr() as usize / std::mem::size_of::<u32>();
    MARGIN + (PAGE_WORDS - ((addr + MARGIN) % PAGE_WORDS)) % PAGE_WORDS
}

/// Both treatments use the exact same Vecs and slice lengths. Only row pitch varies.
pub struct Pair {
    a: Vec<u32>,
    b: Vec<u32>,
    a0: usize,
    b0: usize,
    la: usize,
    lb: usize,
}
impl Pair {
    pub fn new(widest: Layout) -> Self {
        let (la, lb) = (widest.a_len(), widest.b_len());
        let a = vec![GUARD; la + PAGE_WORDS + 2 * MARGIN];
        let b = vec![GUARD; lb + PAGE_WORDS + 2 * MARGIN + widest.phase];
        let a0 = aligned_start(&a);
        let b0 = aligned_start(&b) + widest.phase;
        let pair = Self {
            a,
            b,
            a0,
            b0,
            la,
            lb,
        };
        assert_eq!(pair.offsets(), (0, widest.phase % PAGE_WORDS));
        pair
    }
    pub fn offsets(&self) -> (usize, usize) {
        let phase = |x: &[u32]| (x.as_ptr() as usize / std::mem::size_of::<u32>()) % PAGE_WORDS;
        (phase(&self.a[self.a0..]), phase(&self.b[self.b0..]))
    }
    fn prepare(&mut self, l: Layout) {
        assert!(l.a_len() <= self.la && l.b_len() <= self.lb);
        self.a.fill(GUARD);
        self.b.fill(GUARD);
        for i in 0..l.rows {
            for j in 0..l.cols {
                self.a[self.a0 + i * (l.cols + l.pa) + j] = value(i * l.cols + j);
            }
        }
    }
    // Check every logical word, every gap and both allocation margins.
    fn verify(&self, l: Layout) {
        let guard = |v: &[u32]| assert!(v.iter().all(|&x| x == GUARD), "guard changed");
        guard(&self.a[..self.a0]);
        guard(&self.b[..self.b0]);
        guard(&self.a[self.a0 + l.a_len()..]);
        guard(&self.b[self.b0 + l.b_len()..]);
        for (i, row) in self.a[self.a0..self.a0 + l.a_len()]
            .chunks_exact(l.cols + l.pa)
            .enumerate()
        {
            for (j, &x) in row[..l.cols].iter().enumerate() {
                assert_eq!(x, value(i * l.cols + j), "wrong input at ({i},{j})");
            }
            guard(&row[l.cols..]);
        }
        for (j, row) in self.b[self.b0..self.b0 + l.b_len()]
            .chunks_exact(l.rows + l.pb)
            .enumerate()
        {
            for (i, &x) in row[..l.rows].iter().enumerate() {
                assert_eq!(x, value(i * l.cols + j), "wrong output at ({j},{i})");
            }
            guard(&row[l.rows..]);
        }
    }
    fn run(&mut self, l: Layout, s: Scan, n: usize) {
        let a = &self.a[self.a0..self.a0 + self.la];
        let b = &mut self.b[self.b0..self.b0 + self.lb];
        for _ in 0..n {
            transpose(black_box(a), black_box(&mut *b), black_box(l), black_box(s));
            black_box(&*b);
        }
    }
    pub fn check(&mut self, l: Layout, s: Scan) {
        self.prepare(l);
        self.run(l, s, 1);
        self.verify(l);
    }
    pub fn batch(&mut self, l: Layout, s: Scan, n: usize) -> u64 {
        self.prepare(l);
        self.run(l, s, 2);
        let start = Instant::now();
        self.run(l, s, n);
        let ns = start.elapsed().as_nanos();
        self.verify(l);
        u64::try_from(ns).unwrap()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn visits_once_and_computes_transpose() {
        for (r, c) in [(1, 1), (1, 9), (19, 1), (3, 8), (7, 17), (33, 65), (64, 63)] {
            for (pa, pb, phase) in [(0, 0, 0), (3, 8, 7), (16, 16, 496)] {
                let l = Layout {
                    rows: r,
                    cols: c,
                    pa,
                    pb,
                    phase,
                };
                let mut mem = Pair::new(l);
                for row in [true, false] {
                    for tile in [0, 1, 3, 8, 16, 32, 64] {
                        let s = Scan { row, tile };
                        let mut count = vec![0u8; r * c];
                        s.visit(l, |i, j| {
                            assert!(i < r && j < c);
                            count[i * c + j] += 1;
                        });
                        assert!(count.iter().all(|&n| n == 1));
                        mem.check(l, s);
                    }
                }
            }
        }
    }
    #[test]
    fn sentinel_never_matches_data() {
        assert!((0..B_BASE).all(|n| value(n) != GUARD));
    }
    #[test]
    #[should_panic(expected = "guard changed")]
    fn corrupted_padding_is_detected() {
        let l = Layout {
            rows: 5,
            cols: 7,
            pa: 0,
            pb: 1,
            phase: 1,
        };
        let mut mem = Pair::new(l);
        mem.check(l, Scan { row: true, tile: 0 });
        mem.b[mem.b0 + l.rows] = 0;
        mem.verify(l);
    }
}
