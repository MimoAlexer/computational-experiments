use super::*;
use std::f64::consts::PI;

#[test]
fn exact_circle_keeps_all_turns() {
    for i in 0..1700 {
        let a = TAU * i as f64 / 64.0;
        let (z, theta, _) = kepler(0.0, a);
        assert!((z.q - Vec2(a.cos(), a.sin())).len() < 3e-14);
        assert!((z.v - Vec2(-a.sin(), a.cos())).len() < 3e-14);
        assert!((theta - a).abs() < 4e-14);
    }
}
#[test]
fn ellipse_equation_and_invariants() {
    for e in sweep::ECC {
        for j in 0..=512 {
            let a = j as f64 * TAU / 512.0;
            let (z, _, u) = kepler(e, a);
            assert!((u - e * u.sin() - a % TAU).abs() < 3e-15);
            assert!((z.energy() + 0.5).abs() < 1e-14);
            assert!((z.angular() - (1.0 - e * e).sqrt()).abs() < 2e-15);
        }
    }
}
#[test]
fn explicit_angular_identity_and_central_kicks() {
    for e in sweep::ECC {
        for k in 0..8 {
            let z = kepler(e, TAU * k as f64 / 8.0).0;
            let h = TAU / 256.0;
            for method in [Method::Explicit, Method::Symplectic, Method::Verlet] {
                let mut s = Stepper::new(method, h, z);
                let a = s.step(z).angular();
                let l = z.angular();
                let exact = if method == Method::Explicit {
                    l * (1.0 + h * h / z.q.len().powi(3))
                } else {
                    l
                };
                assert!((a - exact).abs() < 6e-16);
            }
        }
    }
}
#[test]
fn cached_cost_matches_exact_allocation() {
    let z = kepler(0.3, 0.0).0;
    for method in METHODS {
        for work in [true, false] {
            let n = method.steps(work, 128);
            let mut solver = Stepper::new(method, TAU / n as f64, z);
            let mut w = z;
            for _ in 0..n {
                w = solver.step(w);
            }
            assert_eq!(solver.calls, method.cost(n));
            if work {
                assert_eq!(solver.calls, 128);
            }
        }
    }
}
#[test]
fn state_convergence_off_grid() {
    let z = kepler(0.3, TAU / 8.0).0;
    let reference = kepler(0.3, TAU / 8.0 + 2.3).0;
    for (method, expected) in METHODS.into_iter().zip([1.0, 1.0, 2.0, 4.0]) {
        let eval = |n: usize| {
            let mut solver = Stepper::new(method, 2.3 / n as f64, z);
            let mut w = z;
            for _ in 0..n {
                w = solver.step(w);
            }
            w.distance(reference)
        };
        let order = (eval(128) / eval(512)).log2() / 2.0;
        assert!((order - expected).abs() < 0.17, "{method:?} order {order}");
    }
}
#[test]
fn descending_crossing_converges() {
    let initial = kepler(0.3, TAU / 8.0).0;
    for method in METHODS {
        let d = |n| (crossing(method, n, initial).unwrap() - 3.0 * TAU / 8.0).abs();
        assert!(d(512) < d(128));
        assert!(d(512) < 0.1);
    }
}
#[test]
fn verlet_is_time_symmetric() {
    let initial = kepler(0.6, TAU / 8.0).0;
    let mut z = initial;
    for sign in [1.0, -1.0] {
        let mut s = Stepper::new(Method::Verlet, sign * TAU / 512.0, z);
        for _ in 0..512 {
            z = s.step(z);
        }
    }
    assert!(z.distance(initial) < 2e-12);
}
#[test]
fn guards_cover_inadmissible_states() {
    let q = Vec2(1.0, 0.0);
    for (v, h, delta, status) in [
        (1.0, 0.1, 0.1, "ok"),
        (-1.0, 0.1, 0.1, "orientation"),
        (2.0, 0.1, 0.1, "nonnegative_energy"),
        (1.0, 2.0, 0.1, "rate"),
        (1.0, 0.1, PI, "angle"),
        (f64::NAN, 0.1, 0.1, "nonfinite"),
    ] {
        assert_eq!(guard(State { q, v: Vec2(0.0, v) }, h, delta), status);
    }
    assert_eq!(guard(State::default(), 0.1, 0.1), "singular");
}
#[test]
fn hermite_recovers_a_cubic() {
    let z = |x: f64| State {
        q: Vec2(x.powi(3), x * x - 4.0 * x),
        v: Vec2(3.0 * x * x, 2.0 * x - 4.0),
    };
    for j in 0..=100 {
        let t = j as f64 / 100.0;
        assert!((hermite(z(1.0), z(2.0), 1.0, t) - z(1.0 + t).q).len() < 6e-15);
    }
}
#[test]
fn numerical_circle_resolves_multiple_revolutions() {
    let mut z = State {
        q: Vec2(1.0, 0.0),
        v: Vec2(0.0, 1.0),
    };
    let mut s = Stepper::new(Method::Rk4, TAU / 512.0, z);
    let mut angle = Sum::default();
    for i in 1..=512 * 8 {
        let w = s.step(z);
        angle.add(z.q.angle_to(w.q));
        let t = i as f64 * TAU / 512.0;
        assert!((angle.value - t).abs() < 1e-7);
        assert!((w.q - Vec2(t.cos(), t.sin())).len() < 1e-7);
        z = w;
    }
}
