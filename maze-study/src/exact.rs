//! Exhaustive tiny-grid laws with exact, reduced fractions.
//! No Monte Carlo draws or assumptions of uniformity enter this module.
use crate::grid::{Grid, Tree};
use crate::sample::METHODS;
use crate::{writer, TINY};
use std::io::{self, Write};
use std::ops::{Add, Div, Mul, Sub};
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Q(pub i128, pub i128);
pub const ZERO: Q = Q(0, 1);
pub const ONE: Q = Q(1, 1);
impl Q {
    pub fn new(a: i128, b: i128) -> Self {
        assert!(b > 0);
        let (mut x, mut y) = (a.abs(), b);
        while y != 0 {
            (x, y) = (y, x % y);
        }
        Q(a / x, b / x)
    }
    pub fn int(i: usize) -> Self {
        Q(i as i128, 1)
    }
    pub fn abs(self) -> Self {
        Q(self.0.abs(), self.1)
    }
    pub fn f(self) -> f64 {
        self.0 as f64 / self.1 as f64
    }
}
impl Add for Q {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        Q::new(self.0 * r.1 + self.1 * r.0, self.1 * r.1)
    }
}
impl Sub for Q {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        Q::new(self.0 * r.1 - self.1 * r.0, self.1 * r.1)
    }
}
impl Mul for Q {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        Q::new(self.0 * r.0, self.1 * r.1)
    }
}
impl Div for Q {
    type Output = Self;
    fn div(self, r: Self) -> Self {
        Q::new(self.0 * r.1, self.1 * r.0)
    }
}
impl std::fmt::Display for Q {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}/{}", self.0, self.1)
    }
}

/// Determinant of the grid Laplacian with vertices in 'removed' killed.
/// Degrees include incident edges to killed vertices. Bareiss elimination
/// is exact, and these proper principal submatrices are positive definite.
pub fn minor(g: &Grid, removed: usize) -> i128 {
    assert_ne!(removed, 0);
    let keep = (0..g.n)
        .filter(|&v| (removed >> v) & 1 == 0)
        .collect::<Vec<_>>();
    let n = keep.len();
    if n == 0 {
        return 1;
    }
    let mut a = vec![vec![0i128; n]; n];
    for (i, &u) in keep.iter().enumerate() {
        for (j, &v) in keep.iter().enumerate() {
            a[i][j] = if i == j {
                g.neighbors[u].len() as i128
            } else {
                -i128::from(g.neighbors[u].contains(&v))
            };
        }
    }
    let mut prev = 1;
    for k in 0..n - 1 {
        let pivot = a[k][k];
        assert!(pivot > 0);
        for i in k + 1..n {
            for j in k + 1..n {
                let z = a[i][j] * pivot - a[i][k] * a[k][j];
                assert_eq!(z % prev, 0);
                a[i][j] = z / prev;
            }
        }
        prev = pivot;
    }
    a[n - 1][n - 1]
}

pub fn masks(g: &Grid) -> Vec<usize> {
    assert!(g.edges.len() <= 12, "tiny enumerator only");
    let valid = (0..1usize << g.edges.len())
        .filter(|&mask| {
            mask.count_ones() as usize == g.n - 1
                && Tree::from_mask(g, mask).bfs(0).order.len() == g.n
        })
        .collect::<Vec<_>>();
    for root in 0..g.n {
        assert_eq!(minor(g, 1 << root), valid.len() as i128);
    }
    valid
}

fn branch_dfs(g: &Grid, mut stack: Vec<usize>, visited: usize, mask: usize, p: Q, out: &mut [Q]) {
    while let Some(&u) = stack.last() {
        let candidates = g.neighbors[u]
            .iter()
            .copied()
            .filter(|&v| visited & (1 << v) == 0)
            .collect::<Vec<_>>();
        if candidates.is_empty() {
            stack.pop();
            continue;
        }
        let mass = p / Q::int(candidates.len());
        for v in candidates {
            let mut path = stack.clone();
            path.push(v);
            branch_dfs(g, path, visited | (1 << v), mask | g.bit(u, v), mass, out);
        }
        return;
    }
    assert_eq!(visited, (1 << g.n) - 1);
    out[mask] = out[mask] + p;
}

/// The remaining order is exchangeable on all edges crossing components:
/// none could have been rejected previously. Aggregate histories at a forest.
fn merge_law(g: &Grid) -> Vec<Q> {
    let len = 1 << g.edges.len();
    let mut law = vec![ZERO; len];
    law[0] = ONE;
    for _ in 1..g.n {
        let mut next = vec![ZERO; len];
        for (mask, &p) in law.iter().enumerate() {
            if p == ZERO {
                continue;
            }
            let mut component = (0..g.n).collect::<Vec<_>>();
            for (k, &(u, v)) in g.edges.iter().enumerate() {
                if mask & (1 << k) != 0 {
                    let (a, b) = (component[u], component[v]);
                    assert_ne!(a, b);
                    for c in &mut component {
                        if *c == b {
                            *c = a;
                        }
                    }
                }
            }
            let cut = g
                .edges
                .iter()
                .enumerate()
                .filter_map(|(k, &(u, v))| (component[u] != component[v]).then_some(1 << k))
                .collect::<Vec<usize>>();
            let mass = p / Q::int(cut.len());
            for bit in cut {
                next[mask | bit] = next[mask | bit] + mass;
            }
        }
        law = next;
    }
    law
}

struct WalkLaw<'a> {
    grid: &'a Grid,
    det: Vec<i128>,
}
impl WalkLaw<'_> {
    /// Enumerate all simple paths from a launch vertex hitting A for the first time.
    fn paths(&self, a: usize, u: usize, seen: usize, mask: usize, out: &mut Vec<(usize, usize)>) {
        for &v in &self.grid.neighbors[u] {
            let bit = 1 << v;
            if seen & bit != 0 {
                continue;
            }
            let next = mask | self.grid.bit(u, v);
            if a & bit != 0 {
                out.push((seen, next));
            } else {
                self.paths(a, v, seen | bit, next, out);
            }
        }
    }
    /// Last-exit weights for an unweighted walk are products of diagonal
    /// entries of successive inverse killed Laplacians. The ratios telescope along a
    /// path with new vertices S to det(A union S) / det(A).
    fn grow(&self, a: usize, mask: usize, p: Q, out: &mut [Q]) {
        let Some(u) = (0..self.grid.n).find(|&i| a & (1 << i) == 0) else {
            out[mask] = out[mask] + p;
            return;
        };
        let mut choices = Vec::new();
        self.paths(a, u, 1 << u, 0, &mut choices);
        let mut mass = ZERO;
        for (s, edges) in choices {
            let q = Q::new(self.det[a | s], self.det[a]);
            mass = mass + q;
            self.grow(a | s, mask | edges, p * q, out);
        }
        assert_eq!(mass, ONE);
    }
}
pub fn laws(g: &Grid) -> (Vec<usize>, [Vec<Q>; 5]) {
    let valid = masks(g);
    let len = 1 << g.edges.len();
    let mut laws: [Vec<Q>; 5] = std::array::from_fn(|_| vec![ZERO; len]);
    let walker = WalkLaw {
        grid: g,
        det: (0..1 << g.n)
            .map(|a| if a == 0 { 0 } else { minor(g, a) })
            .collect(),
    };
    for root in 0..g.n {
        let mut dfs = vec![ZERO; len];
        let mut wilson = vec![ZERO; len];
        branch_dfs(g, vec![root], 1 << root, 0, ONE, &mut dfs);
        walker.grow(1 << root, 0, ONE, &mut wilson);
        for (index, dist) in [(0, dfs), (3, wilson)] {
            assert_eq!(dist.iter().copied().fold(ZERO, |x, y| x + y), ONE);
            for (mask, &value) in dist.iter().enumerate() {
                laws[index][mask] = laws[index][mask] + value / Q::int(g.n);
            }
            if root == 0 {
                laws[index + 1] = dist;
            }
        }
    }
    laws[2] = merge_law(g);
    for law in &laws {
        assert!(law.iter().all(|q| q.0 >= 0));
        assert_eq!(law.iter().copied().fold(ZERO, |a, b| a + b), ONE);
        assert_eq!(valid.iter().fold(ZERO, |a, &m| a + law[m]), ONE);
    }
    (valid, laws)
}

fn tiny_shape(g: &Grid, mask: usize) -> [Q; 4] {
    let t = Tree::from_mask(g, mask);
    let walk = t.checked(g);
    let leaves = (0..g.n).filter(|&i| t.around(i).len() == 1).count();
    let pairs = Q::int(g.n * (g.n - 1) / 2);
    let mut stretch = ZERO;
    for a in 0..g.n {
        for b in a + 1..g.n {
            stretch = stretch + Q::int(walk.route(g, a, b).0) / Q::int(g.distance(a, b));
        }
    }
    [
        Q::int(leaves) / Q::int(g.n),
        Q(walk.sum_distances() as i128, 1) / pairs,
        Q::int(walk.diameter(&t)),
        stretch / pairs,
    ]
}

pub fn write(dir: &Path) -> io::Result<()> {
    let mut table = writer(dir, "exact.csv")?;
    let mut summary = writer(dir, "laws.csv")?;
    writeln!(
        table,
        "w,h,method,mask,num,den,leaf_fraction,mean_path,diameter,all_pairs_tortuosity"
    )?;
    writeln!(summary,"w,h,method,trees,support,tv_num,tv_den,tv_uniform,min_positive,max_mass,mean_leaf_fraction,mean_path,mean_diameter,mean_tortuosity")?;
    for (w, h) in TINY {
        let g = Grid::new(w, h);
        let (valid, all) = laws(&g);
        println!(
            "Exact {w}x{h}: {} labeled trees, all root cofactors agree",
            valid.len()
        );
        let uniform = ONE / Q::int(valid.len());
        for (method, law) in METHODS.into_iter().zip(all) {
            let mut mean = [ZERO; 4];
            let mut tv = ZERO;
            let mut support = 0;
            let (mut lo, mut hi) = (ONE, ZERO);
            for &mask in &valid {
                let p = law[mask];
                if p != ZERO {
                    support += 1;
                    if (p - lo).0 < 0 {
                        lo = p;
                    }
                    if (p - hi).0 > 0 {
                        hi = p;
                    }
                }
                tv = tv + (p - uniform).abs() / Q::int(2);
                let shape = tiny_shape(&g, mask);
                for j in 0..4 {
                    mean[j] = mean[j] + p * shape[j];
                }
                writeln!(
                    table,
                    "{w},{h},{},{mask},{},{},{},{},{},{}",
                    method.name(),
                    p.0,
                    p.1,
                    shape[0],
                    shape[1],
                    shape[2],
                    shape[3]
                )?;
            }
            writeln!(
                summary,
                "{w},{h},{},{},{support},{},{},{:.12},{lo},{hi},{},{},{},{}",
                method.name(),
                valid.len(),
                tv.0,
                tv.1,
                tv.f(),
                mean[0],
                mean[1],
                mean[2],
                mean[3]
            )?;
        }
    }
    table.flush()?;
    summary.flush()
}
