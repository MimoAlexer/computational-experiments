use super::*;
use crate::rng::mix;
use crate::stats::{mean_interval, Z};
use std::collections::HashSet;
use std::f64::consts::PI;

fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-12, "{x} vs {y}");
}

#[test]
fn stream_known_vectors_and_replay() {
    assert_eq!(mix(0), 0);
    assert_eq!(mix(0x9e3779b97f4a7c15), 0xe220a8397b1dcdaf);
    let base = block(1, 2, 25, 1, 300);
    assert_eq!(base, 0x01021901012c0000);
    let mut a = Stream::new(DEFAULT_SEED, base);
    let mut b = Stream::new(DEFAULT_SEED, base);
    for _ in 0..10000 {
        let x = a.unit();
        assert_eq!(x, b.unit());
        assert!(0.0 < x && x < 1.0);
    }
    assert_ne!(a.word(), Stream::new(0, base).word());
}

#[test]
fn seed_cli_is_unambiguous() {
    assert_eq!(parse_seed("0xff").unwrap(), 255);
    assert_eq!(parse_seed("255").unwrap(), 255);
    assert!(parse_seed("-1").is_err());
    assert!(parse_seed("0xg").is_err());
}

#[test]
#[should_panic]
fn never_spill_into_adjacent_trial() {
    let mut rng = Stream::new(42, 0);
    for _ in 0..65537 {
        std::hint::black_box(rng.word());
    }
}

#[test]
fn disjoint_counter_blocks() {
    let mut seen = HashSet::new();
    for stage in [Stage::Main, Stage::Holdout] {
        for c in cases(stage) {
            for n in SIDES {
                for kind in 1..=6 {
                    for trial in [0, 1, 1023, 2047] {
                        let key = block(stage as u8, c.id, n, kind, trial);
                        assert_eq!(key & 65535, 0);
                        assert!(seen.insert(key));
                    }
                }
            }
        }
        assert!(seen.insert(block(stage as u8, 0, 0, 0, 0)));
        assert!(seen.insert(block(stage as u8, 0, 100, 7, 0)));
    }
}

#[test]
fn campaign_is_balanced_and_split() {
    assert!(SIDES.iter().all(|&n| n % 5 == 0 && 2 * n * n < 65536));
    let core = cases(Stage::Main);
    assert_eq!(core.len(), 36);
    assert_eq!(
        core.iter().map(|c| &c.name).collect::<HashSet<_>>().len(),
        36
    );
    assert!(core.iter().all(|c| c.shape.family() != "annulus"));
    let held = cases(Stage::Holdout);
    assert_eq!(held.len(), 3);
    assert!(held.iter().all(|c| c.shape.family() == "annulus"));
}

#[test]
fn sampler_counts_and_cells() {
    for n in SIDES {
        let r = Stream::new(23, 0);
        let mut counts = [0; 3];
        visit::<0>(n, r, |x, y| {
            let i = counts[0] % n;
            let j = counts[0] / n;
            close(x * n as f64, i as f64 + 0.5);
            close(y * n as f64, j as f64 + 0.5);
            counts[0] += 1;
        });
        let mut bins = HashSet::new();
        visit::<1>(n, r, |x, y| {
            assert!(0.0 < x && x < 1.0 && 0.0 < y && y < 1.0);
            bins.insert(((x * n as f64) as usize, (y * n as f64) as usize));
            counts[1] += 1;
        });
        assert!(bins.len() < n * n);
        visit::<2>(n, r, |x, y| {
            let i = counts[2] % n;
            let j = counts[2] / n;
            assert_eq!(((x * n as f64) as usize, (y * n as f64) as usize), (i, j));
            counts[2] += 1;
        });
        assert_eq!(counts, [n * n; 3]);
    }
}

#[test]
fn every_placement_stays_inside() {
    for c in cases(Stage::Main).into_iter().chain(cases(Stage::Holdout)) {
        let (ex, ey) = match c.shape {
            Shape::Rectangle {
                width,
                height,
                angle_deg,
            } => {
                let (s, t) = angle_deg.to_radians().sin_cos();
                (
                    0.5 * (width * t.abs() + height * s.abs()),
                    0.5 * (width * s.abs() + height * t.abs()),
                )
            }
            Shape::Disk { radius } => (radius, radius),
            Shape::Annulus { outer, .. } => (outer, outer),
            Shape::Stripe { .. } => continue,
        };
        for center in [0.4, 0.6] {
            assert!(
                center - ex > 0.0 && center + ex < 1.0 && center - ey > 0.0 && center + ey < 1.0
            );
        }
    }
}

#[test]
fn compact_area_and_boundaries() {
    let s = Scene::fixed(0);
    let disk = Shape::Disk { radius: 0.25 };
    close(disk.area(), PI / 16.0);
    let p = disk.place(s);
    assert!(p.inside(0.5, 0.5) && !p.inside(0.75, 0.5));
    assert_eq!(count::<0>(p, 4, 0, 0), 4);
    let ring = Shape::Annulus {
        outer: 0.25,
        inner: 0.125,
    };
    close(ring.area(), 3.0 * PI / 64.0);
    let q = ring.place(s);
    assert!(!q.inside(0.5, 0.5) && q.inside(0.625, 0.5) && !q.inside(0.75, 0.5));
}

#[test]
fn rotated_rectangle_matches_local_points() {
    for angle_deg in [0.0, 1.0, 15.0, 30.0, 45.0, 90.0, 132.0] {
        let rect = Shape::Rectangle {
            width: 0.5,
            height: 0.125,
            angle_deg,
        };
        close(rect.area(), 1.0 / 16.0);
        let s = Scene {
            dx: -0.07,
            dy: 0.08,
            phase: 0.0,
        };
        let p = rect.place(s);
        let (sn, cs) = angle_deg.to_radians().sin_cos();
        for (u, v, expected) in [
            (0.24, 0.06, true),
            (0.24, -0.063, false),
            (-0.251, 0.0, false),
            (0.0, 0.0, true),
        ] {
            assert_eq!(
                p.inside(0.43 + cs * u - sn * v, 0.58 + sn * u + cs * v),
                expected
            );
        }
    }
}

#[test]
fn stripe_phase_wrap_and_half_open_edges() {
    let mut p = Scene::fixed(0);
    p.phase = 0.0;
    let stripe = Shape::Stripe {
        a: 4,
        b: 0,
        percent: 25,
    }
    .place(p);
    assert!(stripe.inside(0.0, 0.0));
    assert!(stripe.inside(0.25, 0.5));
    assert!(!stripe.inside(0.0625, 0.5));
    assert!(!stripe.inside(0.249, 0.5));
    p.phase = 0.5;
    let q = Shape::Stripe {
        a: 4,
        b: 0,
        percent: 25,
    }
    .place(p);
    assert!(q.inside(0.125, 0.5));
}

#[test]
fn same_wavelength_different_counts() {
    for (k, expected) in [(0, 0), (1, 625)] {
        let s = Scene::fixed(k);
        let all = Shape::Stripe {
            a: 25,
            b: 0,
            percent: 20,
        }
        .place(s);
        let tilted = Shape::Stripe {
            a: 24,
            b: 7,
            percent: 20,
        }
        .place(s);
        assert_eq!(count::<0>(all, 25, 0, 0), expected);
        assert_eq!(count::<0>(tilted, 25, 0, 0), 125);
    }
    let a = stripe_law(25, 25, 0, 20);
    let b = stripe_law(25, 24, 7, 20);
    close(a.rmse, 0.4);
    close(b.rmse, 0.0);
    assert_eq!((a.m, b.m), (1, 25));
}

#[test]
fn exact_residue_law_against_phase_sweep() {
    // 100 equally spaced phases with a non-boundary origin integrate the
    // first and second moments exactly for these divisors of 100.
    for n in [10, 20, 25, 50] {
        for (a, b) in [(25, 0), (24, 7), (20, 15), (25, 1), (3, 4), (100, 0)] {
            for percent in [20, 37] {
                let law = stripe_law(n, a, b, percent);
                let shape = Shape::Stripe { a, b, percent };
                let mut mean = 0.0;
                let mut mse = 0.0;
                let mut upper = 0;
                for k in 0..100 {
                    let s = Scene {
                        dx: 0.0,
                        dy: 0.0,
                        phase: (k as f64 + 0.137) / 100.0,
                    };
                    let hits = count::<0>(shape.place(s), n, 0, 0) as usize;
                    assert!(hits == law.low_hits || hits == law.high_hits);
                    upper += usize::from(hits > law.low_hits);
                    let err = hits as f64 / (n * n) as f64 - shape.area();
                    mean += err;
                    mse += err * err;
                }
                close(mean / 100.0, 0.0);
                close((mse / 100.0).sqrt(), law.rmse);
                close(upper as f64 / 100.0, law.prob_high);
            }
        }
    }
}

#[test]
fn tails_intervals_and_first_tie() {
    let v = [-0.2, 0.2, 0.0, 0.0].map(Moments::of);
    let s = Summary::new(&v);
    close(s.bias.est, 0.0);
    close(s.bias.hi, Z * (0.08_f64 / 12.0).sqrt());
    close(s.rmse.est, 0.02_f64.sqrt());
    close(s.rmse.lo, 0.0);
    let t = tails(&v);
    close(t.mae, 0.1);
    close(t.p95, 0.2);
    close(t.rate, 0.5);
    assert_eq!(t.worst, 0);
    let ci = mean_interval([2.5, 2.5, 2.5].into_iter());
    close(ci.lo, ci.hi);
    let u = (1..=20).map(|j| Moments::of(j as f64)).collect::<Vec<_>>();
    close(tails(&u).p95, 19.0);
}

#[test]
fn pooling_uses_squared_errors_not_squared_bias() {
    let mut m = Moments::of(-0.25);
    m.add(Moments::of(0.25));
    m.divide(2);
    close(m.e, 0.0);
    close(m.sq, 0.0625);
    let p = Summary::new(&[m, m]);
    close(p.rmse.est, 0.25);
}

#[test]
fn bootstrap_resamples_paired_ids() {
    let v: Vec<_> = (0..SHIFTS)
        .map(|j| Moments::of(if j % 2 == 0 { 0.25 } else { 0.75 }))
        .collect();
    let values = [v.clone(), v, vec![Moments::of(0.0); SHIFTS]];
    let x = bootstrap(Stage::Main, 42, &values);
    close(x[0].lo, 0.0);
    close(x[0].hi, 0.0);
    assert!(x[1].hi > x[1].est && x[1].lo < x[1].est);
    close(x[1].hi, -x[2].lo);
}
