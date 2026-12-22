//! Per-reference 3C classification. The fully associative shadow is a linked
//! list, while each real set uses a packed move-to-front stack of line tags.
use crate::grid::{model_jobs, KEY, WAYS};
use crate::transpose::{Layout, Scan, B_BASE, LINE_WORDS};
use std::io::{self, BufRead, Write};

const NONE: usize = usize::MAX;
const NEVER: usize = NONE - 1;
const OUT: usize = NONE - 2;
const BASE_LINE: usize = B_BASE / LINE_WORDS;
const LINES: usize = 512;
const CODES: [u8; 4] = *b"HCXK";
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Prior {
    Cold,
    In,
    Out,
}
#[derive(Clone, Copy)]
struct Links {
    prev: usize,
    next: usize,
}
struct Shadow {
    nodes: Vec<Links>,
    head: usize,
    tail: usize,
    len: usize,
    cap: usize,
}
impl Shadow {
    fn new(cap: usize, universe: usize) -> Self {
        assert!(cap > 0);
        Self {
            nodes: vec![
                Links {
                    prev: NONE,
                    next: NEVER
                };
                universe
            ],
            head: NONE,
            tail: NONE,
            len: 0,
            cap,
        }
    }
    #[inline]
    fn access(&mut self, id: usize) -> Prior {
        if self.head == id {
            return Prior::In;
        }
        let Links { prev, next } = self.nodes[id];
        let prior = if next == NEVER || next == OUT {
            if self.len == self.cap {
                let old = self.tail;
                self.tail = self.nodes[old].prev;
                self.nodes[old].next = OUT;
                if self.tail == NONE {
                    self.head = NONE;
                } else {
                    self.nodes[self.tail].next = NONE;
                }
            } else {
                self.len += 1;
            }
            if next == NEVER {
                Prior::Cold
            } else {
                Prior::Out
            }
        } else {
            // A hit moves this node to the head, including on a set-cache hit.
            self.nodes[prev].next = next;
            if next == NONE {
                self.tail = prev;
            } else {
                self.nodes[next].prev = prev;
            }
            Prior::In
        };
        self.nodes[id] = Links {
            prev: NONE,
            next: self.head,
        };
        if self.head == NONE {
            self.tail = id;
        } else {
            self.nodes[self.head].prev = id;
        }
        self.head = id;
        prior
    }
}

#[derive(Default, Clone, Debug)]
struct Counts {
    by_op: [[u64; 4]; 2],
    set_hit_shadow_miss: [u64; 2],
}
impl Counts {
    fn check(&self, n: usize) {
        for op in 0..2 {
            assert_eq!(self.by_op[op].iter().sum::<u64>(), n as u64);
            assert!(self.set_hit_shadow_miss[op] <= self.by_op[op][0]);
        }
    }
    fn string(&self, sep: &str) -> String {
        self.by_op
            .iter()
            .flatten()
            .map(u64::to_string)
            .collect::<Vec<_>>()
            .join(sep)
    }
}
struct Sets {
    ways: usize,
    nsets: usize,
    tags: Vec<usize>,
    counts: Counts,
}
impl Sets {
    fn new(nsets: usize, ways: usize) -> Self {
        assert!(nsets > 0 && ways > 0);
        Self {
            ways,
            nsets,
            tags: vec![NONE; nsets * ways],
            counts: Counts::default(),
        }
    }
    #[inline]
    fn access(&mut self, line: usize, prior: Prior, op: usize) -> usize {
        let lo = (line % self.nsets) * self.ways;
        let stack = &mut self.tags[lo..lo + self.ways];
        let mut carry = line;
        let mut hit = false;
        for x in stack.iter_mut() {
            std::mem::swap(x, &mut carry);
            if carry == line {
                hit = true;
                break;
            }
            if carry == NONE {
                break;
            }
        }
        let kind = if hit {
            debug_assert_ne!(prior, Prior::Cold);
            if prior != Prior::In {
                self.counts.set_hit_shadow_miss[op] += 1;
            }
            0
        } else {
            match prior {
                Prior::Cold => 1,
                Prior::In => 2,
                Prior::Out => 3,
            }
        };
        self.counts.by_op[op][kind] += 1;
        kind
    }
}

fn matrix(l: Layout, s: Scan, cap: usize, ways: &[usize]) -> Vec<Sets> {
    // Compact node indices only for the shadow. The set index always uses the
    // actual synthetic line number, with the original distance between A and B.
    assert!(l.a_len() <= B_BASE);
    let a_lines = l.a_len().div_ceil(LINE_WORDS);
    let b_lines = (l.phase + l.b_len()).div_ceil(LINE_WORDS);
    let mut shadow = Shadow::new(cap, a_lines + b_lines);
    let mut caches: Vec<_> = ways
        .iter()
        .map(|&w| {
            assert_eq!(cap % w, 0);
            Sets::new(cap / w, w)
        })
        .collect();
    s.visit(l, |i, j| {
        let a = (i * (l.cols + l.pa) + j) / LINE_WORDS;
        let b = (l.phase + j * (l.rows + l.pb) + i) / LINE_WORDS;
        let a_prior = shadow.access(a);
        let b_prior = shadow.access(a_lines + b);
        for cache in &mut caches {
            cache.access(a, a_prior, 0);
            cache.access(BASE_LINE + b, b_prior, 1);
        }
    });
    for x in &caches {
        x.counts.check(l.count());
    }
    caches
}

pub fn sweep(out: &mut impl Write) -> io::Result<()> {
    writeln!(out,"{KEY},ways,sets,broad,dense,read_hit,read_cold,read_conflict,read_capacity,write_hit,write_cold,write_conflict,write_capacity,read_hit_shadow_miss,write_hit_shadow_miss")?;
    let mut rows = 0;
    for job in model_jobs() {
        let choices = if job.broad { &WAYS[..] } else { &[8][..] };
        let caches = matrix(job.layout(job.p), job.scan, LINES, choices);
        let key = job.key();
        for cache in caches {
            let c = cache.counts;
            let dense = job.dense && cache.ways == 8;
            writeln!(
                out,
                "{key},{},{},{},{},{},{},{}",
                cache.ways,
                cache.nsets,
                job.broad as u8,
                dense as u8,
                c.string(","),
                c.set_hit_shadow_miss[0],
                c.set_hit_shadow_miss[1]
            )?;
            rows += 1;
        }
    }
    assert_eq!(rows, 192660);
    eprintln!("Model: {rows} distinct cache cases.");
    Ok(())
}

pub fn probe(matrix_input: bool, out: &mut impl Write) -> io::Result<()> {
    for line in io::stdin().lock().lines() {
        let line = line?;
        let t: Vec<_> = line.split_whitespace().collect();
        let number = |i: usize| t[i].parse::<usize>().expect("expected an unsigned integer");
        if matrix_input {
            assert_eq!(t.len(), 9);
            let l = Layout {
                rows: number(0),
                cols: number(1),
                pa: number(2),
                pb: number(3),
                phase: number(4),
            };
            assert!(
                l.rows > 0
                    && l.cols > 0
                    && l.rows <= 2048
                    && l.cols <= 2048
                    && l.pa <= 256
                    && l.pb <= 256
                    && l.phase <= 4096
            );
            let s = Scan {
                row: match t[5] {
                    "row" => true,
                    "col" => false,
                    _ => panic!("expected row or col"),
                },
                tile: number(6),
            };
            let (sets, ways) = (number(7), number(8));
            assert!(s.tile <= 2048 && (1..=4096).contains(&sets) && (1..=256).contains(&ways));
            let caches = matrix(l, s, sets * ways, &[ways]);
            writeln!(out, "{}", caches[0].counts.string(" "))?;
        } else {
            assert!(t.len() >= 3);
            let (sets, ways) = (number(0), number(1));
            assert!((1..=4096).contains(&sets) && (1..=256).contains(&ways));
            let mut shadow = Shadow::new(sets * ways, 1024);
            let mut cache = Sets::new(sets, ways);
            for index in 2..t.len() {
                let id = number(index);
                assert!(id < 1024);
                let prior = shadow.access(id);
                let k = cache.access(id, prior, 0);
                if index > 2 {
                    write!(out, " ")?;
                }
                write!(
                    out,
                    "{}{}",
                    CODES[k] as char,
                    if prior == Prior::In { 'h' } else { 'm' }
                )?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn excess_is_not_conflict() {
        let mut shadow = Shadow::new(2, 4);
        let mut cache = Sets::new(2, 1);
        let mut fa = 0;
        for x in [0, 1, 3, 0] {
            let p = shadow.access(x);
            fa += usize::from(p != Prior::In);
            cache.access(x, p, 0);
        }
        assert_eq!(cache.counts.by_op[0], [1, 3, 0, 0]);
        assert_eq!(cache.counts.set_hit_shadow_miss[0], 1);
        assert_eq!(fa, 4);
    }
    #[test]
    fn full_associativity_eliminates_conflicts() {
        for row in [true, false] {
            for tile in [0, 3, 8] {
                let l = Layout {
                    rows: 21,
                    cols: 34,
                    pa: 3,
                    pb: 7,
                    phase: 2,
                };
                let c = matrix(l, Scan { row, tile }, 8, &[1, 2, 4, 8]);
                for op in 0..2 {
                    assert_eq!(c[3].counts.by_op[op][2], 0);
                    assert_eq!(c[3].counts.set_hit_shadow_miss[op], 0);
                }
            }
        }
    }
}
