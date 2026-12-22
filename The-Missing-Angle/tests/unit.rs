use super::*;
fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{} != {}", a, b);
}
fn example() -> Case {
    Case {
        name: "synthetic".into(),
        start: Pt(UNIT, 3 * UNIT),
        end: Pt(7 * UNIT, 3 * UNIT),
        rects: vec![Rect(Pt(3 * UNIT, UNIT), Pt(5 * UNIT, 4 * UNIT))],
    }
}
#[test]
fn crossing_with_two_free_endpoints() {
    let r = Rect(Pt(10, 10), Pt(12, 20));
    for (a, b) in [
        (Pt(0, 14), Pt(23, 14)),
        (Pt(11, 0), Pt(11, 25)),
        (Pt(9, 9), Pt(14, 14)),
        (Pt(10, 10), Pt(12, 20)),
    ] {
        assert!(!r.excludes(a) && !r.excludes(b));
        assert!(r.hits(a, b) && r.hits(b, a));
    }
}
#[test]
fn every_boundary_and_point_touch_is_legal() {
    let r = Rect(Pt(10, 10), Pt(20, 20));
    for (a, b) in [
        (Pt(0, 10), Pt(30, 10)),
        (Pt(20, 0), Pt(20, 25)),
        (Pt(4, 20), Pt(26, 20)),
        (Pt(10, 4), Pt(10, 29)),
        (Pt(0, 20), Pt(20, 0)),
        (Pt(0, 0), Pt(10, 10)),
        (Pt(10, 10), Pt(10, 10)),
    ] {
        assert!(!r.hits(a, b) && !r.hits(b, a));
    }
}
#[test]
fn inside_or_inward_contacts() {
    let r = Rect(Pt(10, 10), Pt(20, 20));
    for (a, b) in [
        (Pt(12, 12), Pt(12, 12)),
        (Pt(10, 10), Pt(11, 11)),
        (Pt(15, 9), Pt(15, 12)),
        (Pt(10, 15), Pt(22, 15)),
    ] {
        assert!(r.hits(a, b) && r.hits(b, a));
    }
}
#[test]
fn one_tick_around_tangency() {
    let r = Rect(Pt(40, 40), Pt(60, 60));
    for shift in [-1, 0, 1] {
        assert_eq!(r.hits(Pt(0, 80 + shift), Pt(80 + shift, 0)), shift > 0);
    }
}
#[test]
fn primitive_nested_symmetric_directions() {
    let mut prev = vec![];
    for k in SIZES {
        let v = directions(k);
        assert_eq!(v.len(), k);
        assert!(prev.iter().all(|d| v.contains(d)));
        for &p in &v {
            assert_ne!(p, Pt(0, 0));
            assert!(v.contains(&Pt(-p.0, -p.1)) && v.contains(&Pt(p.1, p.0)));
            near(norm(p, k), p.len());
        }
        prev = v;
    }
}
#[test]
fn free_norm_closed_forms_and_nesting() {
    for x in -8_i32..=8 {
        for y in -8_i32..=8 {
            let p = Pt(x, y);
            let m = x.abs().max(y.abs()) as f64;
            let n = x.abs().min(y.abs()) as f64;
            near(norm(p, 4), m + n);
            near(norm(p, 8), m + (2f64.sqrt() - 1.0) * n);
            let mut prev = f64::INFINITY;
            for k in SIZES {
                let len = norm(p, k);
                assert!(len >= p.len() - 1e-10 && len <= prev + 1e-10);
                prev = len;
            }
        }
    }
}
#[test]
fn exact_reference_around_one_rectangle() {
    let c = example();
    let v = Visibility::build(&c);
    let e = v.solve(0);
    near(e.cost, 2.0 * 5f64.sqrt() + 2.0);
    assert_eq!(turns(&e.path), 2);
    near(v.solve(4).cost, 8.0);
    near(v.solve(8).cost, 4.0 + 2.0 * 2f64.sqrt());
    for k in [16, 32] {
        near(v.solve(k).cost, e.cost);
    }
}
#[test]
fn grid_agrees_at_aligned_corners() {
    let c = example();
    let v = Visibility::build(&c);
    for k in SIZES {
        for q in [1, 2, 4] {
            let result = grid(&c, q, k);
            near(result.cost, v.solve(k).cost);
            assert_eq!(result.attempts, (result.settled - 1) * k);
            near(result.cost, euclidean(&result.path));
        }
    }
}
#[test]
fn sliver_cannot_be_tunnelled_through() {
    let mut c = example();
    c.rects = vec![Rect(Pt(3 * UNIT + 21, UNIT), Pt(3 * UNIT + 22, 4 * UNIT))];
    for k in SIZES {
        let w = grid(&c, 1, k);
        assert!(w.cost > 6.0 && w.path.iter().any(|p| p.1 >= 4 * UNIT || p.1 <= UNIT));
    }
}
#[test]
fn labels_and_turns_are_reproducible() {
    let mut c = example();
    c.rects.clear();
    c.end = Pt(6 * UNIT, 5 * UNIT);
    let a = grid(&c, 1, 8);
    let b = grid(&c, 1, 8);
    assert_eq!((a.path, a.settled), (b.path, b.settled));
    assert_eq!(
        turns(&[Pt(0, 0), Pt(1, 1), Pt(3, 3), Pt(1, 1), Pt(0, 1)]),
        2
    );
}
#[test]
fn decimal_input_does_not_round_geometry() {
    let c = load_cases(
        "id,split,sx,sy,gx,gy,rectangles\nT,phase,1,3,7,3,3.1 1.5 5 4.8\n",
        "calibration",
    );
    assert_eq!(c[0].rects[0].0, Pt(744, 360));
    assert_eq!(c[0].rects[0].1, Pt(1200, 1152));
}
#[test]
fn grid_adjacent_costs_and_settlements() {
    let c = Case {
        name: "tiny".into(),
        start: Pt(0, 0),
        end: Pt(UNIT, 0),
        rects: vec![],
    };
    for k in SIZES {
        let g = grid(&c, 1, k);
        near(g.cost, 1.0);
        assert_eq!(g.settled, 2);
        assert_eq!(g.attempts, k);
        assert_eq!(turns(&g.path), 0);
    }
}
