use super::*;
use crate::grid::Cubic;
use crate::march::SQRT3;
use crate::model::{Frame, SplitMix, FAR, SEED};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a} != {b}");
}

#[test]
fn seed_and_camera() {
    let mut r = SplitMix(0);
    close(r.uniform(), 0.8833108082136426);
    let f = Frame::new();
    close(f.x.dot(f.y), 0.);
    close(f.y.dot(f.z), 0.);
    close(f.z.dot(f.x), 0.);
    close((f.x.cross(f.y) - f.z).len(), 0.);
    for a in ANGLES {
        for ray in rays(N, a, true) {
            close(ray.d.len(), 1.);
            assert!(ray.o.len() < 4. && ray.at(FAR).len() < 4.);
        }
    }
}

#[test]
fn plate_interval_and_edge() {
    let shape = Shape::new(Scene::Plate, 0.25);
    let ray = shape.frame.ray(0., 0., 0);
    let iv = shape.first(ray).unwrap();
    close(iv.lo, 2.875);
    close(iv.hi, 3.125);
    close(shape.distance(ray.at(3.)), -0.125);
    close(shape.distance(shape.frame.world(V(1.8, 1.4, 0.))), 0.5);
    assert!(shape.first(shape.frame.ray(1.51, 0., 0)).is_none());
    let oblique = shape.first(shape.frame.ray(0., 0., 60)).unwrap();
    close(oblique.lo, 2.75);
    close(oblique.hi, 3.25);
}

#[test]
fn analytic_bore_and_two_walls() {
    // Unit geometry checks only. No grid, camera sweep or tuning on the holdout.
    let shape = Shape::new(Scene::Ring, 0.2);
    let f = shape.frame;
    assert!(shape.first(f.ray(0., 0., 0)).is_none());
    let top = shape.first(f.ray(1.16, 0., 0)).unwrap();
    close(top.lo, 2.625);
    close(top.hi, 3.375);
    let radial = shape
        .first(Ray {
            o: f.world(V(-3., 0., 0.)),
            d: f.x,
        })
        .unwrap();
    close(radial.lo, 1.74);
    close(radial.hi, 1.94);
    let inside = shape
        .first(Ray {
            o: V::default(),
            d: f.x,
        })
        .unwrap();
    close(inside.lo, 1.06);
    close(inside.hi, 1.26);
    close(shape.distance(V::default()), 1.06);
    close(shape.distance(f.world(V(1.16, 0., 0.))), -0.1);
}

#[test]
fn polynomial_interior_minimum_and_tangent() {
    for (coeff, first) in [
        ([0.1875, -1., 1., 0.], 0.25),
        ([0.25, -1., 1., 0.], 0.5),
        ([0.08, -0.66, 1.5, -1.], 0.2),
        ([0.5, -1., 0., 0.], 0.5),
        ([0., 0., 0., 0.], 0.),
        ([1., -1., 0., 0.], 1.),
    ] {
        let mut r = Roots::default();
        Cubic(coeff).search(0., 1., &mut r);
        close(r.zero.unwrap(), first);
        assert!(r.epsilon.unwrap() <= first);
    }
    let mut r = Roots::default();
    Cubic([0.25005, -1., 1., 0.]).search(0., 1., &mut r);
    assert!(r.zero.is_none() && r.epsilon.is_some());
}
#[test]
fn cubic_matches_direct_weights() {
    let a = [0.1, -0.5, 0.7, 0.2, 0.4, 1.2, -0.3, 0.9];
    let lo = [0.3, 0., 0.7];
    let hi = [1., 0.85, 0.22];
    let p = Cubic::segment(a, lo, hi);
    for i in 0..=100 {
        let s = i as f64 / 100.;
        let mut expected = 0.;
        for (k, v) in a.iter().enumerate() {
            let mut w = 1.;
            for j in 0..3 {
                let x = lo[j] + s * (hi[j] - lo[j]);
                w *= if k & (1 << j) != 0 { x } else { 1. - x };
            }
            expected += v * w;
        }
        close(p.eval(s), expected);
    }
}

#[test]
fn trilinear_bound_and_convexity() {
    let s = Shape::new(Scene::Plate, 0.125);
    let h = 0.25;
    let offset = offsets()[0];
    let grid = Grid::new(s, h, offset);
    let mut r = SplitMix(SEED ^ 3);
    for k in -10..=10 {
        let p = (offset + V(k as f64, 0., 0.)) * h;
        close(grid.at(p), s.distance(p));
    }
    for _ in 0..20000 {
        let p = V(r.uniform() - 0.5, r.uniform() - 0.5, r.uniform() - 0.5) * 5.;
        let v = grid.at(p);
        let d = s.distance(p);
        assert!(v >= d - 1e-12 && v - d <= SQRT3 * h * 0.5 + 1e-12);
        let q = p + V(r.uniform() - 0.5, r.uniform() - 0.5, r.uniform() - 0.5) * h;
        assert!((grid.at(q) - v).abs() <= SQRT3 * (p - q).len() + 1e-12);
    }
}

#[test]
fn grid_plane_and_axis_parallel_traversal() {
    let shape = Shape::new(Scene::Bead, 1.);
    let grid = Grid::new(shape, 0.25, V::default());
    for sign in [-1., 1.] {
        let r = Ray {
            o: V(sign * 3., 0., 0.),
            d: V(-sign, 0., 0.),
        };
        let roots = grid.roots(r);
        close(roots.zero.unwrap(), 2.5);
        close(roots.epsilon.unwrap(), 2.5 - EPS);
        assert!(roots.near);
    }
    let r = Ray {
        o: V(-3., 1., 0.),
        d: V(1., 0., 0.),
    };
    assert!(grid.roots(r).zero.is_none());
}

#[test]
fn budget_and_threshold_are_separate() {
    let shape = Shape::new(Scene::Plate, 0.25);
    let ray = shape.frame.ray(0., 0., 60);
    let grid = Grid::new(shape, 0.25, V::default());
    let tr = Tracer { shape, grid: &grid };
    assert_eq!(
        tr.trace(ray, Method::Exact, Some(2.75), 1, EPS, |_, _, _, _| {})
            .end,
        End::Cap
    );
    let r = shape.frame.ray(1.5 + EPS / 2., 0., 0);
    assert!(shape.first(r).is_none());
    assert_eq!(tr.run(r, Method::Exact, None).end, End::Hit);
}

#[test]
fn slab_calibration() {
    let mut w = Vec::new();
    controls(&mut w).unwrap();
    assert!(String::from_utf8(w).unwrap().contains("0.5,4096,2048,2048"));
}
#[test]
fn bead_exhibits_full_skip() {
    let mut w = Vec::new();
    witness(&mut w).unwrap();
    assert!(String::from_utf8(w).unwrap().contains("divided,0,"));
}
#[test]
fn paired_plate_reference_checks() {
    let shape = Shape::new(Scene::Plate, 0.0625);
    let grid = Grid::new(shape, 0.125, offsets()[2]);
    let tr = Tracer { shape, grid: &grid };
    for a in ANGLES {
        for ray in rays(9, a, true) {
            let obs = observe(&tr, ray);
            assert!(!obs.out[0].crossed && !obs.out[2].crossed && !obs.out[3].crossed);
            if obs.truth.is_some() {
                assert_eq!(obs.out[0].end, End::Hit);
                assert_eq!(obs.out[3].end, End::Hit);
            }
        }
    }
}
