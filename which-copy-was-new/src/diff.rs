//! The entire diff API. Only visible line symbols cross this boundary.
//! Add carries the inserted literal, so replay never has to read target text.
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Op {
    Keep,
    Drop,
    Add(u16),
}
use Op::*;

pub type Patch = Vec<Op>;
pub type Method = fn(&[u16], &[u16]) -> Patch;
pub const METHODS: [(&str, Method); 3] = [
    ("myers", myers),
    ("patience", patience),
    ("context", context),
];

pub fn tape(p: &[Op]) -> String {
    p.iter()
        .map(|op| match op {
            Keep => '=',
            Drop => '-',
            Add(_) => '+',
        })
        .collect()
}

// The trace stores a snapshot of the previous wavefront at each edit depth.
// k = x - y. At equal predecessor x the deletion advances x by one.
fn down(v: &[isize], idx: usize, k: isize, d: isize) -> bool {
    k == -d || (k != d && v[idx - 1] < v[idx + 1])
}
pub fn myers(a: &[u16], b: &[u16]) -> Patch {
    let (n, m) = (a.len() as isize, b.len() as isize);
    let limit = n + m;
    let off = limit + 1;
    let mut v = vec![-1; (2 * limit + 3) as usize];
    v[(off + 1) as usize] = 0;
    let mut trace = Vec::new();
    for d in 0..=limit {
        trace.push(v.clone());
        for k in (-d..=d).step_by(2) {
            let idx = (k + off) as usize;
            let mut x = if down(&v, idx, k, d) {
                v[idx + 1]
            } else {
                v[idx - 1] + 1
            };
            let mut y = x - k;
            while x < n && y < m && a[x as usize] == b[y as usize] {
                x += 1;
                y += 1;
            }
            v[idx] = x;
            if x == n && y == m {
                let mut rev = Vec::with_capacity(limit as usize);
                for depth in (1..=d).rev() {
                    let prev = &trace[depth as usize];
                    let diag = x - y;
                    let insertion = down(prev, (diag + off) as usize, diag, depth);
                    let pk = if insertion { diag + 1 } else { diag - 1 };
                    let px = prev[(pk + off) as usize];
                    let py = px - pk;
                    while x > px && y > py {
                        rev.push(Keep);
                        x -= 1;
                        y -= 1;
                    }
                    if insertion {
                        y -= 1;
                        rev.push(Add(b[y as usize]));
                    } else {
                        x -= 1;
                        rev.push(Drop);
                    }
                    assert_eq!((x, y), (px, py));
                }
                assert_eq!(x, y);
                rev.extend(std::iter::repeat(Keep).take(x as usize));
                rev.reverse();
                return rev;
            }
        }
    }
    unreachable!("deleting everything then inserting everything always works")
}

fn unique(s: &[u16]) -> BTreeMap<u16, Option<usize>> {
    let mut map = BTreeMap::new();
    for (i, &v) in s.iter().enumerate() {
        map.entry(v).and_modify(|p| *p = None).or_insert(Some(i));
    }
    map
}

fn anchors(a: &[u16], b: &[u16]) -> Vec<(usize, usize)> {
    let (left, right) = (unique(a), unique(b));
    let candidates: Vec<_> = a
        .iter()
        .enumerate()
        .filter_map(|(i, v)| match (left.get(v), right.get(v)) {
            (Some(Some(_)), Some(Some(j))) => Some((i, *j)),
            _ => None,
        })
        .collect();
    // For each length keep the least new-side tail so far. Store predecessor
    // links to recover one increasing sequence in old-side order.
    let mut tails: Vec<usize> = Vec::new();
    let mut prev = vec![None; candidates.len()];
    for (q, &(_, j)) in candidates.iter().enumerate() {
        let pos = tails.partition_point(|&u| candidates[u].1 < j);
        if pos > 0 {
            prev[q] = Some(tails[pos - 1]);
        }
        if pos == tails.len() {
            tails.push(q);
        } else {
            tails[pos] = q;
        }
    }
    let mut selected = Vec::new();
    let mut last = tails.last().copied();
    while let Some(q) = last {
        selected.push(candidates[q]);
        last = prev[q];
    }
    selected.reverse();
    selected
}

fn region(a: &[u16], b: &[u16], out: &mut Patch) {
    if a.is_empty() {
        out.extend(b.iter().copied().map(Add));
        return;
    }
    if b.is_empty() {
        out.extend(std::iter::repeat(Drop).take(a.len()));
        return;
    }
    let pins = anchors(a, b);
    if pins.is_empty() {
        out.extend(myers(a, b));
        return;
    }
    let (mut x, mut y) = (0, 0);
    for (i, j) in pins {
        region(&a[x..i], &b[y..j], out);
        out.push(Keep);
        x = i + 1;
        y = j + 1;
    }
    region(&a[x..], &b[y..], out);
}
pub fn patience(a: &[u16], b: &[u16]) -> Patch {
    let mut out = Vec::new();
    region(a, b, &mut out);
    out
}

// Each boundary agrees only with the corresponding boundary. Left and right
// context are computed on the full, unedited snapshots, even at hunk edges.
fn neighbors(a: &[u16], b: &[u16], i: usize, j: usize) -> usize {
    let left = match (i, j) {
        (0, 0) => true,
        (0, _) | (_, 0) => false,
        _ => a[i - 1] == b[j - 1],
    };
    usize::from(left) + usize::from(a.get(i + 1) == b.get(j + 1))
}
type Quality = (usize, usize);
fn extended(tail: Quality, bonus: usize) -> Quality {
    (tail.0 + 1, tail.1 + bonus)
}

// Lexicographic maximization makes every extra retained line worth more than
// all context bonuses. Forward tie order among equal scores is =, -, +.
pub fn context(a: &[u16], b: &[u16]) -> Patch {
    let (n, m) = (a.len(), b.len());
    let w = m + 1;
    let mut q = vec![(0, 0); (n + 1) * w];
    for i in (0..n).rev() {
        for j in (0..m).rev() {
            let k = i * w + j;
            let mut best = q[k + w].max(q[k + 1]);
            if a[i] == b[j] {
                best = best.max(extended(q[k + w + 1], neighbors(a, b, i, j)));
            }
            q[k] = best;
        }
    }
    let (mut i, mut j) = (0, 0);
    let mut out = Vec::new();
    while i < n || j < m {
        let k = i * w + j;
        if i < n && j < m && a[i] == b[j] && q[k] == extended(q[k + w + 1], neighbors(a, b, i, j)) {
            out.push(Keep);
            i += 1;
            j += 1;
        } else if i < n && q[k] == q[k + w] {
            out.push(Drop);
            i += 1;
        } else {
            assert!(j < m && q[k] == q[k + 1]);
            out.push(Add(b[j]));
            j += 1;
        }
    }
    out
}
