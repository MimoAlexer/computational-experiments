//! Kernels keep their evaluation order explicit. No compensated or fused
//! operations are silently substituted for the named formulas.
use std::thread;

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct State {
    pub n: usize,
    pub mean: f64,
    pub m2: f64,
}
impl State {
    #[inline]
    pub fn push(&mut self, x: f64) {
        self.n += 1;
        let d = x - self.mean;
        self.mean += d / self.n as f64;
        self.m2 += d * (x - self.mean);
    }
    #[inline]
    pub fn merge(self, b: Self) -> Self {
        if self.n == 0 {
            return b;
        }
        if b.n == 0 {
            return self;
        }
        let n = self.n + b.n;
        let d = b.mean - self.mean;
        let factor = (self.n as f64 * b.n as f64) / (n as f64);
        Self {
            n,
            mean: self.mean + d * (b.n as f64 / n as f64),
            m2: (self.m2 + b.m2) + (d * d) * factor,
        }
    }
    pub fn variance(self) -> f64 {
        assert_ne!(self.n, 0);
        self.m2 / self.n as f64
    }
}

pub fn raw(x: &[f64]) -> f64 {
    assert!(!x.is_empty());
    let (mut sum, mut squares) = (0.0, 0.0);
    for &v in x {
        sum += v;
        squares += v * v;
    }
    let mean = sum / x.len() as f64;
    squares / x.len() as f64 - mean * mean
}
pub fn two_pass<const CORRECT: bool>(x: &[f64]) -> f64 {
    assert!(!x.is_empty());
    let n = x.len() as f64;
    let mut sum = 0.0;
    for &v in x {
        sum += v;
    }
    let m = sum / n;
    let (mut ss, mut s) = (0.0, 0.0);
    for &v in x {
        let d = v - m;
        ss += d * d;
        if CORRECT {
            s += d;
        }
    }
    if CORRECT {
        ss -= (s * s) / n;
    }
    ss / n
}
pub fn welford(x: &[f64], origin: f64) -> State {
    let mut a = State::default();
    for &v in x {
        a.push(v - origin);
    }
    a
}
pub fn leaves(x: &[f64], chunk: usize, origin: f64) -> Vec<State> {
    x.chunks(chunk).map(|v| welford(v, origin)).collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tree {
    Left,
    Right,
    Balanced,
}
pub const TREES: [Tree; 3] = [Tree::Left, Tree::Right, Tree::Balanced];
impl Tree {
    pub fn label(self) -> &'static str {
        match self {
            Self::Left => "left",
            Self::Right => "right",
            Self::Balanced => "balanced",
        }
    }
}
/// Collapse an owned scratch slice, carrying a final unpaired node unchanged.
pub fn balanced_in_place(nodes: &mut [State]) -> State {
    assert!(!nodes.is_empty());
    let mut live = nodes.len();
    while live > 1 {
        for i in 0..live / 2 {
            nodes[i] = nodes[2 * i].merge(nodes[2 * i + 1]);
        }
        if live % 2 == 1 {
            nodes[live / 2] = nodes[live - 1];
        }
        live = live.div_ceil(2);
    }
    nodes[0]
}
pub fn reduce(nodes: &[State], tree: Tree) -> State {
    assert!(!nodes.is_empty());
    match tree {
        Tree::Left => nodes.iter().copied().reduce(State::merge).unwrap(),
        Tree::Right => nodes
            .iter()
            .rev()
            .copied()
            .reduce(|b, a| a.merge(b))
            .unwrap(),
        Tree::Balanced => balanced_in_place(&mut nodes.to_vec()),
    }
}

/// Static, contiguous assignments. Output order follows indices, even if a
/// worker finishes early. The sequential tail avoids tiny worker launches.
fn indexed_map<F>(n: usize, workers: usize, f: F) -> Vec<State>
where
    F: Fn(usize) -> State + Sync,
{
    assert!(n > 0 && workers > 0);
    if workers == 1 || n < 4 {
        return (0..n).map(f).collect();
    }
    let mut dest = vec![State::default(); n];
    let width = n.div_ceil(workers);
    let f = &f;
    thread::scope(|scope| {
        for (j, out) in dest.chunks_mut(width).enumerate() {
            scope.spawn(move || {
                for (i, v) in out.iter_mut().enumerate() {
                    *v = f(j * width + i);
                }
            });
        }
    });
    dest
}

pub fn threaded_leaves(x: &[f64], chunk: usize, origin: f64, workers: usize) -> Vec<State> {
    indexed_map(x.len().div_ceil(chunk), workers, |i| {
        let start = i * chunk;
        welford(&x[start..(start + chunk).min(x.len())], origin)
    })
}
/// Parallelize independent joins at each balanced level. Left and right
/// folds have a serial dependency between their subsequent joins.
pub fn threaded_balanced(mut v: Vec<State>, workers: usize) -> State {
    assert!(!v.is_empty());
    while v.len() > 1 {
        v = indexed_map(v.len().div_ceil(2), workers, |i| {
            if 2 * i + 1 == v.len() {
                v[2 * i]
            } else {
                v[2 * i].merge(v[2 * i + 1])
            }
        });
    }
    v[0]
}
