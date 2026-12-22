//! Deterministic tests, including explicit paths on every labeled tiny tree.
use crate::exact::{laws, masks, minor, ONE, Q, ZERO};
use crate::grid::{Grid, Tree};
use crate::measure::{measure, PAIRS};
use crate::rng::{seed, Rng};
use crate::sample::{Method, METHODS};
use crate::stats::{verdict, Stats};
use crate::TINY;
use std::collections::HashSet;
#[test]
fn grid_bit_order_and_distances() {
    let g = Grid::new(3, 2);
    assert_eq!(
        g.edges,
        vec![(0, 1), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (4, 5)]
    );
    assert_eq!(g.bit(4, 1), 8);
    assert_eq!(g.distance(2, 3), 3);
    for (w, h) in [(3, 3), (64, 16), (16, 64)] {
        let g = Grid::new(w, h);
        assert_eq!((0..g.n).filter(|&i| g.boundary(i)).count(), 2 * (w + h) - 4);
    }
}

#[test]
fn reduced_fractions_and_killed_minors() {
    assert_eq!(Q::new(-3, 9) + Q(1, 3), ZERO);
    assert_eq!(Q(4, 9) / Q(8, 3), Q(1, 6));
    let g = Grid::new(2, 2);
    assert_eq!(minor(&g, 1), 4);
    assert_eq!(minor(&g, 3), 3);
    assert_eq!(minor(&g, 9), 4);
    assert_eq!(minor(&g, 15), 1);
}

#[test]
fn exact_tree_counts_and_support() {
    for ((w, h), (count, support)) in TINY.into_iter().zip([
        (4, [4, 2, 4, 4, 4]),
        (15, [14, 4, 15, 15, 15]),
        (192, [88, 14, 192, 192, 192]),
    ]) {
        let g = Grid::new(w, h);
        let (valid, all) = laws(&g);
        assert_eq!(valid.len(), count);
        for (law, k) in all.iter().zip(support) {
            assert_eq!(law.iter().filter(|&&p| p != ZERO).count(), k);
            assert_eq!(valid.iter().fold(ZERO, |s, &i| s + law[i]), ONE);
        }
        for m in valid {
            assert_eq!(all[3][m], ONE / Q::int(count));
            assert_eq!(all[4][m], all[3][m]);
            if w == 2 {
                assert_eq!(all[0][m], all[3][m]);
                assert_eq!(all[2][m], all[3][m]);
            }
        }
    }
}

#[test]
fn full_kruskal_permutations_on_ladder() {
    fn visit(g: &Grid, order: &mut [usize], k: usize, hist: &mut [usize]) {
        if k < order.len() {
            for i in k..order.len() {
                order.swap(k, i);
                visit(g, order, k + 1, hist);
                order.swap(k, i);
            }
        } else {
            let mut mask = 0;
            for &e in order.iter() {
                let (a, b) = g.edges[e];
                if !Tree::from_mask(g, mask).bfs(a).order.contains(&b) {
                    mask |= 1 << e;
                }
            }
            hist[mask] += 1;
        }
    }
    let g = Grid::new(3, 2);
    let mut hist = vec![0; 128];
    visit(&g, &mut [0, 1, 2, 3, 4, 5, 6], 0, &mut hist);
    let (_, dist) = laws(&g);
    assert_eq!(hist.iter().sum::<usize>(), 5040);
    for (i, &v) in hist.iter().enumerate() {
        assert_eq!(Q::new(v as i128, 5040), dist[2][i]);
    }
}

fn explicit_path(t: &Tree, a: usize, b: usize, prev: usize) -> Option<Vec<usize>> {
    if a == b {
        return Some(vec![b]);
    }
    for &u in t.around(a) {
        if u == prev {
            continue;
        }
        if let Some(mut p) = explicit_path(t, u, b, a) {
            p.push(a);
            return Some(p);
        }
    }
    None
}
#[test]
fn every_tiny_path_and_shape() {
    for (w, h) in TINY {
        let g = Grid::new(w, h);
        for mask in masks(&g) {
            let t = Tree::from_mask(&g, mask);
            let walk = t.checked(&g);
            assert_eq!(usize::from_str_radix(&t.hex(&g), 16).unwrap(), mask);
            assert_eq!(t.tiny_mask(&g), mask);
            let (mut sum, mut diameter) = (0, 0);
            for a in 0..g.n {
                for b in a + 1..g.n {
                    let p = explicit_path(&t, a, b, g.n).unwrap();
                    let turns = p
                        .windows(3)
                        .filter(|p| p[0].abs_diff(p[1]) != p[1].abs_diff(p[2]))
                        .count();
                    assert_eq!(walk.route(&g, a, b), (p.len() - 1, turns));
                    assert_eq!(walk.route(&g, b, a), (p.len() - 1, turns));
                    sum += p.len() - 1;
                    diameter = diameter.max(p.len() - 1);
                }
            }
            assert_eq!(walk.sum_distances(), sum as u64);
            assert_eq!(walk.diameter(&t), diameter);
        }
    }
}

#[test]
fn snake_fixture_including_bends_and_perimeter() {
    let g = Grid::new(3, 3);
    let mut t = Tree::new(9);
    for ab in [0, 1, 2, 5, 4, 3, 6, 7, 8].windows(2) {
        t.add(ab[0], ab[1]);
    }
    let result = measure(&g, &t, &[(0, 8); PAIRS]);
    assert_eq!(
        result.x,
        [
            2. / 9.,
            10. / 3.,
            8.,
            2.,
            0.25,
            0.,
            8.,
            4. / 7.,
            8.,
            4.,
            0.25,
            4.
        ]
    );
    assert_eq!(result.paths, [(8, 4); PAIRS]);
    let direct = measure(&g, &t, &[(5, 4); PAIRS]);
    assert_eq!(direct.x[7], 0.);
    assert_eq!(direct.x[3], 1.);
}

#[test]
fn random_stream_reference_vector() {
    let mut r = Rng::new(0);
    let got: [u64; 5] = std::array::from_fn(|_| r.next());
    assert_eq!(
        got,
        [
            0x53175d61490b23df,
            0x61da6f3dc380d507,
            0x5c0fdf91ec9a7bfc,
            0x02eebf8c3bbe5e1a,
            0x7eca04ebaf4a5eea
        ]
    );
    assert_eq!(seed(2, 1, 0, 0, 3), 0xb216d648aa4ffeb5);
}

#[test]
fn distinct_large_stream_keys_and_pair_endpoints() {
    let mut seen = HashSet::new();
    for g in 0..4 {
        for p in 0..2 {
            for i in 0..1024 {
                for tag in 1..=5 {
                    let k = seed(2, g, p, i, tag);
                    assert!(seen.insert(k));
                    let (a, b) = Rng::new(k).pair(11);
                    assert!(a != b && a < 11 && b < 11);
                }
            }
        }
    }
}

#[test]
fn roots_are_interventions_and_kruskal_is_rootless() {
    let g = Grid::new(8, 7);
    for k in 0..12 {
        let masks = METHODS.map(|m| m.generate(&g, 0, k).hex(&g));
        assert_eq!(masks[0], masks[1]);
        assert_eq!(masks[3], masks[4]);
        assert_eq!(Method::Kruskal.generate(&g, 42, k).hex(&g), masks[2]);
        assert_eq!(Method::Kruskal.root(4), None);
    }
}

#[test]
fn production_shapes_and_degenerate_grids() {
    for (w, h) in [
        (1, 1),
        (1, 9),
        (7, 1),
        (3, 3),
        (3, 9),
        (9, 3),
        (16, 16),
        (64, 16),
        (64, 64),
    ] {
        let g = Grid::new(w, h);
        for m in METHODS {
            for k in [0, 1, 128, u64::MAX] {
                let t = m.generate(&g, g.n - 1, k);
                let walk = t.checked(&g);
                if w == 1 || h == 1 {
                    assert_eq!(walk.diameter(&t), g.n - 1);
                }
                if g.n > 1 {
                    assert_eq!(walk.route(&g, 0, g.n - 1).0, walk.depth[g.n - 1]);
                }
            }
        }
    }
}

#[test]
#[should_panic]
fn reject_grid_wrap() {
    let g = Grid::new(3, 2);
    let mut t = Tree::new(6);
    for i in 0..5 {
        t.add(i, i + 1);
    }
    t.checked(&g);
}

#[test]
#[should_panic]
fn reject_correct_edge_count_but_disconnected() {
    let g = Grid::new(3, 2);
    let mut t = Tree::new(6);
    for (i, j) in [(0, 1), (1, 4), (4, 3), (3, 0), (2, 5)] {
        t.add(i, j);
    }
    t.checked(&g);
}

#[test]
fn sample_uncertainty_and_critical_decisions() {
    let s = Stats::new(&[1., 2., 3.]);
    assert_eq!((s.mean, s.sd), (2., 1.));
    assert!((s.se - 1. / 3f64.sqrt()).abs() < 1e-14);
    assert_eq!(verdict(0.1, 1.), "supports");
    assert_eq!(verdict(-1., -0.1), "counterexample");
    assert_eq!(verdict(0., 1.), "inconclusive");
    assert_eq!(verdict(-0.01, 0.), "inconclusive");
    assert_eq!(verdict(-1., 1.), "inconclusive");
}
#[test]
fn complete_census_vs_explicit_tiny_paths() {
    for (w, h) in TINY {
        let g = Grid::new(w, h);
        for mask in masks(&g) {
            let t = Tree::from_mask(&g, mask);
            let mut expected = vec![0u64; w + h - 1];
            for a in 0..g.n {
                for b in a + 1..g.n {
                    let p = explicit_path(&t, a, b, g.n).unwrap();
                    expected[g.distance(a, b)] += (p.len() - 1) as u64;
                }
            }
            assert_eq!(crate::census::buckets(&g, &t), expected);
        }
    }
}
