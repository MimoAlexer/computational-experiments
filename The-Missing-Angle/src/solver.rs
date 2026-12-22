//! Dijkstra on an implicit grid and on an explicit corner graph.
use crate::geometry::*;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
const NONE: usize = usize::MAX;

#[derive(Clone, Copy, Debug, PartialEq)]
struct Item {
    dist: f64,
    id: usize,
}
impl Eq for Item {}
impl Ord for Item {
    fn cmp(&self, b: &Self) -> Ordering {
        b.dist
            .total_cmp(&self.dist)
            .then_with(|| b.id.cmp(&self.id))
    }
}
impl PartialOrd for Item {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        Some(self.cmp(b))
    }
}

pub struct Witness {
    pub cost: f64,
    pub path: Vec<Pt>,
    pub settled: usize,
    pub attempts: usize,
}
fn trace(end: usize, pred: &[usize], get: impl Fn(usize) -> Pt) -> Vec<Pt> {
    let mut id = end;
    let mut out = Vec::new();
    loop {
        out.push(get(id));
        if pred[id] == NONE {
            break;
        }
        id = pred[id];
        assert!(out.len() <= pred.len());
    }
    out.reverse();
    out
}
// A canonical five-count representation avoids order-dependent roundoff
// among permutations of the same moves. Priority comparisons use binary64.
#[derive(Clone, Copy, Default)]
struct Counts([u32; 5]);
impl Counts {
    fn extended(mut self, kind: usize) -> Self {
        self.0[kind] += 1;
        self
    }
    fn value(self) -> f64 {
        let [a, b, c, d, e] = self.0;
        a as f64
            + (b as f64) * 2f64.sqrt()
            + (c as f64) * 5f64.sqrt()
            + (d as f64) * 10f64.sqrt()
            + (e as f64) * 13f64.sqrt()
    }
}
fn class(d: Pt) -> usize {
    match d.dot(d) {
        1 => 0,
        2 => 1,
        5 => 2,
        10 => 3,
        13 => 4,
        _ => unreachable!(),
    }
}
pub fn grid(c: &Case, q: i32, k: usize) -> Witness {
    assert_eq!(UNIT % q, 0);
    let step = UNIT / q;
    let w = WIDTH * q + 1;
    let h = HEIGHT * q + 1;
    let index = |p: Pt| ((p.1 / step) * w + p.0 / step) as usize;
    let point = |id: usize| Pt((id as i32 % w) * step, (id as i32 / w) * step);
    let (start, goal) = (index(c.start), index(c.end));
    assert_eq!(point(start), c.start);
    assert_eq!(point(goal), c.end);
    let offsets: Vec<_> = directions(k)
        .into_iter()
        .map(|d| (Pt(d.0 * step, d.1 * step), class(d)))
        .collect();
    let n = (w * h) as usize;
    let mut dist = vec![f64::INFINITY; n];
    dist[start] = 0.0;
    let mut coeff = vec![Counts::default(); n];
    let mut pred = vec![NONE; n];
    let mut settled = 0;
    let mut attempts = 0;
    let mut queue = BinaryHeap::from([Item {
        id: start,
        dist: 0.0,
    }]);
    while let Some(Item { id, dist: du }) = queue.pop() {
        if du > dist[id] {
            continue;
        }
        settled += 1;
        if id == goal {
            let path = trace(id, &pred, point);
            return Witness {
                cost: du / (q as f64),
                path,
                settled,
                attempts,
            };
        }
        let a = point(id);
        for &(d, kind) in &offsets {
            attempts += 1;
            let b = Pt(a.0 + d.0, a.1 + d.1);
            if !b.inside_box() {
                continue;
            }
            let j = index(b);
            // Rejections without a relaxation are harmless. Every accepted
            // step must pass the whole-segment test.
            if dist[j] <= du {
                continue;
            }
            let next = coeff[id].extended(kind);
            let alt = next.value();
            if alt < dist[j] && c.clear(a, b) {
                dist[j] = alt;
                pred[j] = id;
                coeff[j] = next;
                queue.push(Item { id: j, dist: alt });
            }
        }
    }
    panic!("no path for {} q={} k={}", c.name, q, k);
}

pub struct Visibility {
    pub pts: Vec<Pt>,
    edges: Vec<Vec<usize>>,
    start: usize,
    goal: usize,
}
impl Visibility {
    pub fn build(c: &Case) -> Self {
        let mut pts = vec![c.start, c.end];
        for r in &c.rects {
            pts.extend(r.corners());
        }
        pts.sort_by_key(|p| (p.1, p.0));
        pts.dedup();
        let n = pts.len();
        assert_eq!(n, 2 + 4 * c.rects.len());
        let mut edges = vec![Vec::new(); n];
        for i in 0..n {
            for j in 0..i {
                if c.clear(pts[i], pts[j]) {
                    edges[i].push(j);
                    edges[j].push(i);
                }
            }
        }
        let start = pts.iter().position(|&p| p == c.start).unwrap();
        let goal = pts.iter().position(|&p| p == c.end).unwrap();
        Self {
            pts,
            edges,
            start,
            goal,
        }
    }
    pub fn solve(&self, k: usize) -> Witness {
        let n = self.pts.len();
        let mut dist = vec![f64::INFINITY; n];
        dist[self.start] = 0.0;
        let mut pred = vec![NONE; n];
        let mut settled = 0;
        let mut queue = BinaryHeap::from([Item {
            id: self.start,
            dist: 0.0,
        }]);
        while let Some(Item { id, dist: du }) = queue.pop() {
            if du > dist[id] {
                continue;
            }
            settled += 1;
            if id == self.goal {
                return Witness {
                    cost: du / UNIT as f64,
                    path: trace(id, &pred, |i| self.pts[i]),
                    settled,
                    attempts: n * (n - 1) / 2,
                };
            }
            for &j in &self.edges[id] {
                let alt = du + norm(self.pts[j].minus(self.pts[id]), k);
                if alt < dist[j] {
                    dist[j] = alt;
                    pred[j] = id;
                    queue.push(Item { id: j, dist: alt });
                }
            }
        }
        panic!("disconnected reference graph");
    }
}
