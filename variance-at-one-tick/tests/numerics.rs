use variance_at_one_tick::data::{
    numerator, Distribution as D, Order, Sample, Spec, SplitMix64, ALL_ORDERS,
};
use variance_at_one_tick::kernels::{self as k, State, Tree, TREES};
use variance_at_one_tick::study::{self, Estimate};

const A: f64 = 4503599627370496.0;
fn base() -> Spec {
    Spec {
        dist: D::Uniform,
        seed: 10001,
        n: 4096,
        p: 38,
        scale: 0,
        base_q: 6,
    }
}
fn rare(n: usize, dist: D) -> Sample {
    Sample::new(Spec {
        n,
        dist,
        p: 42,
        scale: 10,
        base_q: 4,
        seed: 0,
    })
    .unwrap()
}
fn tree(x: &[f64], c: usize, t: Tree) -> f64 {
    k::reduce(&k::leaves(x, c, 0.0), t).variance()
}

#[test]
fn fixed_prng_stream_and_prefix() {
    let mut r = SplitMix64(0);
    assert_eq!(r.word(), 0xe220a8397b1dcdaf);
    assert_eq!(r.word(), 0x6e789e6aa1b965f4);
    for dist in [D::Uniform, D::Triangular] {
        let a = Spec {
            dist,
            n: 51,
            ..base()
        }
        .ticks();
        let b = Spec {
            dist,
            n: 53,
            ..base()
        }
        .ticks();
        assert_eq!(a, b[..51]);
    }
}

#[test]
fn extremes_reorders_without_dropping_the_middle() {
    let a = [5., -2., 0., 1., 1., 3., 4.];
    assert_eq!(Order::Extremes.apply(&a), [-2., 5., 0., 4., 1., 3., 1.]);
    for o in ALL_ORDERS {
        assert_eq!(
            Order::Ascending.apply(&o.apply(&a)),
            Order::Ascending.apply(&a)
        );
    }
}

#[test]
fn integer_reference_matches_sum_of_all_pairwise_squared_distances() {
    for dist in [
        D::Uniform,
        D::Triangular,
        D::Alternating,
        D::Rare1,
        D::Rare2,
    ] {
        for p in [0, 42, 43, 49, 51, 54, 58] {
            for q in [-7, -5, 0, 4, 6] {
                let s = Sample::new(Spec {
                    dist,
                    n: 35,
                    p,
                    base_q: q,
                    scale: -12,
                    ..base()
                })
                .unwrap();
                for values in [&s.latent, &s.stored] {
                    let mut total = 0i128;
                    for i in 0..values.len() {
                        for j in 0..i {
                            total += i128::from(values[i] - values[j]).pow(2);
                        }
                    }
                    assert_eq!(numerator(values), total);
                }
            }
        }
    }
}
#[test]
fn ties_to_even_and_storage_collapse() {
    for sign in [-1.0, 1.0] {
        let b = sign * A;
        let half = std::hint::black_box(sign * 0.5);
        assert_eq!(b + half, b);
        assert_eq!(b + sign + half, b + 2.0 * sign);
    }
    let s = Sample::new(Spec {
        dist: D::Alternating,
        p: 43,
        n: 4,
        ..base()
    })
    .unwrap();
    assert_eq!(s.latent_num, 4);
    assert_eq!(s.stored_num, 0);
    assert_eq!(s.changed, 2);
    assert_eq!(s.stored, [0, 0, 0, 0]);
}

#[test]
fn control_regime_has_no_storage_error() {
    for p in [0, 12, 27, 38, 42] {
        let s = Sample::new(Spec { p, ..base() }).unwrap();
        assert_eq!(s.changed, 0);
        assert_eq!(s.latent_num, s.stored_num);
    }
}

#[test]
fn limits_are_checked_before_allocation() {
    for bad in [
        Spec { n: 0, ..base() },
        Spec { n: 65537, ..base() },
        Spec { p: 59, ..base() },
        Spec {
            scale: 13,
            ..base()
        },
        Spec {
            base_q: i32::MIN,
            ..base()
        },
    ] {
        assert!(Sample::new(bad).is_err());
    }
    for scale in [-12, 12] {
        for p in [0, 42, 43, 58] {
            assert!(Sample::new(Spec {
                scale,
                p,
                n: 65536,
                base_q: -7,
                ..base()
            })
            .is_ok());
        }
    }
}

#[test]
fn state_identity_and_chunk_carry() {
    let x = [1., 2., 3., 4., 5.];
    let state = k::welford(&x, 0.0);
    assert_eq!(state.merge(State::default()), state);
    assert_eq!(State::default().merge(state), state);
    for c in 1..=6 {
        for t in TREES {
            assert_eq!(tree(&x, c, t), 2.0);
        }
    }
}

#[test]
fn fixed_cases_are_mathematically_equivalent_on_small_dyadics() {
    for e in study::estimates(&[1., 3., 5., 7.], &[1, 2, 4]) {
        assert_eq!(e.value, 5.0);
    }
    for x in [vec![3.], vec![3.; 9], vec![0.; 3]] {
        for e in study::estimates(&x, &[1, 2, 4]) {
            assert_eq!(e.status(true), "true_zero");
        }
    }
}

#[test]
fn alternating_example_distinguishes_two_observation_leaf_from_pairwise_merge() {
    let x = [A, A + 1.0, A, A + 1.0];
    let y = [A + 1.0, A, A + 1.0, A];
    assert_eq!(tree(&x, 1, Tree::Balanced), 0.25);
    assert_eq!(tree(&x, 1, Tree::Left), 0.3125);
    assert_eq!(tree(&y, 1, Tree::Balanced), 0.25);
    assert_eq!(tree(&x, 2, Tree::Balanced), 0.5);
    assert_eq!(tree(&y, 2, Tree::Balanced), 0.0);
    assert_eq!(k::welford(&x, 0.0).variance(), 0.5);
    // The third observation adds 1 to M2 in a single four-reading stream.
    // In two independent length-2 leaves it starts a new state instead.
    assert_eq!(k::welford(&y[..2], 0.0).variance(), 0.0);
    assert_eq!(k::welford(&y, 0.0).variance(), 0.25);
}

#[test]
fn exhaustive_singleton_parity_law_through_length_eight() {
    for n in [2, 4, 8] {
        for shift in [0, 1] {
            for mask in 0..(1usize << n) {
                let x = (0..n)
                    .map(|i| A + (shift + ((mask >> i) & 1)) as f64)
                    .collect::<Vec<_>>();
                let odd = x.iter().filter(|v| v.to_bits() % 2 == 1).count();
                let mixed = odd != 0 && odd != n;
                let expected = if mixed {
                    odd as f64 / (2 * n) as f64
                } else {
                    0.0
                };
                assert_eq!(tree(&x, 1, Tree::Balanced), expected);
            }
        }
    }
}

#[test]
fn rare_last_at_powers_of_two_and_translation() {
    for e in 2..=16 {
        let n = 1usize << e;
        let nf = n as f64;
        let v = (nf - 1.) / (nf * nf);
        for dist in [D::Rare1, D::Rare2] {
            let s = rare(n, dist);
            assert_eq!(s.changed, 0);
            assert_eq!(s.range_bound(), 0.25);
            let target = if dist == D::Rare1 {
                (nf - 1.) / (2. * nf)
            } else {
                1. / (2. * nf)
            };
            assert_eq!(tree(&s.x, 1, Tree::Balanced), target);
            assert_eq!(tree(&s.x, 1, Tree::Left), v);
            assert_eq!(tree(&s.x, 4, Tree::Balanced), 1. / nf);
            let shifted = k::leaves(&s.x, 1, s.x[0]);
            assert_eq!(k::reduce(&shifted, Tree::Balanced).variance(), v);
        }
    }
}
#[test]
fn odd_tail_is_carried_and_changes_the_result() {
    let n = 4097;
    let s = rare(n, D::Rare1);
    let truth = 4096.0 / (4097.0 * 4097.0);
    let given = tree(&s.x, 1, Tree::Balanced);
    let sorted = tree(&Order::Ascending.apply(&s.x), 1, Tree::Balanced);
    assert!((given / truth - 1.).abs() < 1e-15);
    assert!(sorted / truth > 2048.);
}
#[test]
fn signed_failures_are_preserved() {
    assert_eq!(k::raw(&rare(4096, D::Rare1).x), 0.0);
    assert!(k::raw(&rare(4096, D::Rare2).x) < 0.0);
    let status = |value: f64, z| {
        Estimate {
            method: "raw",
            chunk: 0,
            tree: "none",
            value,
        }
        .status(z)
    };
    assert_eq!(status(-0., false), "false_zero");
    assert_eq!(status(-0., true), "true_zero");
    assert_eq!(status(1., true), "false_positive");
    assert_eq!(status(-1., false), "negative");
    assert_eq!(status(f64::INFINITY, true), "nonfinite");
    assert_eq!(status(f64::NAN, false), "nonfinite");
}
#[test]
fn scaling_by_a_power_of_two_preserves_normalized_results() {
    let s = Sample::new(base()).unwrap();
    let r = study::estimates(&s.x, &[1, 16, 64, 257]);
    for scale in [-12, 12] {
        let t = Sample::new(Spec { scale, ..base() }).unwrap();
        for (a, b) in r.iter().zip(study::estimates(&t.x, &[1, 16, 64, 257])) {
            assert_eq!(a.value * 2f64.powi(2 * scale), b.value);
        }
    }
}
#[test]
fn parallel_computation_keeps_odd_leaves_and_global_origin() {
    let s = Sample::new(Spec {
        n: 111,
        p: 48,
        ..base()
    })
    .unwrap();
    let reference = k::leaves(&s.x, 10, s.x[0]);
    for workers in [1, 2, 3] {
        let v = k::threaded_leaves(&s.x, 10, s.x[0], workers);
        assert_eq!(v, reference);
        assert_eq!(
            k::threaded_balanced(v, workers),
            k::reduce(&reference, Tree::Balanced)
        );
    }
}
#[test]
fn predeclared_grid_is_complete() {
    let plans = study::grid();
    assert_eq!(plans.len(), 1384);
    let total: usize = plans
        .iter()
        .map(|p| p.orders.len() * (5 + 6 * p.chunks.len()))
        .sum();
    assert_eq!(total, 117228);
    assert_eq!(plans.iter().filter(|p| p.suite == "map").count(), 544);
    assert_eq!(plans.iter().filter(|p| p.suite == "cross").count(), 256);
}
