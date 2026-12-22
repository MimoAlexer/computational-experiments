//! Per-tree observations. A sampled route is never an independent maze replicate.
use crate::grid::{Grid, Tree};
pub const PAIRS: usize = 32;
pub const K: usize = 12;
pub const METRICS: [&str; K] = [
    "leaf_fraction",
    "mean_path",
    "diameter",
    "tortuosity",
    "perimeter_leaf",
    "interior_leaf",
    "sample_length",
    "turn_fraction",
    "nw_se",
    "ne_sw",
    "perimeter_minus_interior",
    "nw_se_minus_ne_sw",
];
pub type Values = [f64; K];
pub type Pairs = [(usize, usize); PAIRS];
pub struct Observation {
    pub leaves: usize,
    pub outer: usize,
    pub inner: usize,
    pub sum_dist: u64,
    pub turns: usize,
    pub slots: usize,
    pub paths: Pairs,
    pub x: Values,
}

pub fn measure(g: &Grid, t: &Tree, pairs: &Pairs) -> Observation {
    assert!(g.w > 2 && g.h > 2);
    let walk = t.checked(g);
    let (mut outer, mut inner) = (0, 0);
    let mut branching = 0;
    for i in 0..g.n {
        let degree = t.around(i).len();
        if degree == 1 {
            if g.boundary(i) {
                outer += 1;
            } else {
                inner += 1;
            }
        }
        branching += degree.saturating_sub(2);
    }
    let leaves = outer + inner;
    assert_eq!(leaves, branching + 2);
    let inside = (g.w - 2) * (g.h - 2);
    let perimeter = g.n - inside;
    let edge_frac = outer as f64 / perimeter as f64;
    let core_frac = inner as f64 / inside as f64;
    let sum_dist = walk.sum_distances();
    let diameter = walk.diameter(t);
    let mut tortuosity = 0.;
    let (mut turns, mut slots) = (0, 0);
    let paths = pairs.map(|(a, b)| {
        let (length, bends) = walk.route(g, a, b);
        let direct = g.distance(a, b);
        assert!(direct > 0 && length >= direct && length <= diameter && (length - direct) % 2 == 0);
        assert!(bends < length);
        tortuosity += length as f64 / direct as f64;
        turns += bends;
        slots += length - 1;
        (length, bends)
    });
    let nw_se = walk.depth[g.n - 1] as f64;
    let ne_sw = walk.route(g, g.w - 1, g.n - g.w).0 as f64;
    let x = [
        leaves as f64 / g.n as f64,
        sum_dist as f64 / ((g.n as u64 * (g.n - 1) as u64 / 2) as f64),
        diameter as f64,
        tortuosity / PAIRS as f64,
        edge_frac,
        core_frac,
        (slots + PAIRS) as f64 / PAIRS as f64,
        turns as f64 / slots.max(1) as f64,
        nw_se,
        ne_sw,
        edge_frac - core_frac,
        nw_se - ne_sw,
    ];
    Observation {
        leaves,
        outer,
        inner,
        sum_dist,
        turns,
        slots,
        paths,
        x,
    }
}
