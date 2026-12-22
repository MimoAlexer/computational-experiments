use crate::metrics::{assess, closure, reaches, Counts, Error, Method, METHODS};
use crate::model::{build, design, hybrid, stamp, Factors, Spec, Trace};

fn fixture(name: &str) -> Trace {
    build(&Spec {
        name: name.to_owned(),
        split: "exact",
        factors: Factors::default(),
    })
}
fn run(f: Factors) -> Trace {
    build(&Spec {
        name: "unit".into(),
        split: "development",
        factors: f,
    })
}
fn order(t: &Trace, m: Method) -> Vec<usize> {
    let stamps = stamp(t);
    let mut ids: Vec<usize> = (0..stamps.len()).collect();
    ids.sort_unstable_by_key(|&j| {
        let e = t.events[j];
        (m.key(&stamps[j]), e.node, e.seq)
    });
    ids
}

#[test]
fn twin_hand_calculation() {
    let t = fixture("twin");
    let s = stamp(&t);
    let expected = [
        (10000, 1, (10000, 0), [1, 0, 0, 0]),
        (11000, 1, (11000, 0), [0, 0, 1, 0]),
        (8000, 2, (10000, 1), [1, 1, 0, 0]),
        (9000, 3, (10000, 2), [1, 2, 0, 0]),
        (15000, 4, (15000, 0), [2, 2, 0, 0]),
        (17000, 2, (17000, 0), [0, 0, 1, 1]),
        (18000, 3, (18000, 0), [0, 0, 1, 2]),
        (20000, 4, (20000, 0), [0, 0, 2, 2]),
    ];
    for (i, x) in s.iter().enumerate() {
        assert_eq!((x.corrected, x.lamport, x.hlc, x.vector), expected[i]);
        assert_eq!((x.raw, 0), x.raw_hlc);
    }
    let [r, c, l, h, u] = assess(&t, &s);
    assert_eq!(r, u);
    assert_eq!(
        r.causal,
        Counts {
            total: 12,
            inv: 0,
            ties: 0
        }
    );
    assert_eq!(c.causal.inv, 2);
    assert_eq!(
        c.messages,
        Counts {
            total: 4,
            inv: 1,
            ties: 0
        }
    );
    assert_eq!(c.locals.inv, 0);
    assert_eq!(
        (l.concurrent.total, l.concurrent.ties, l.concurrent.inv),
        (16, 4, 3)
    );
    assert_eq!(
        (h.concurrent.total, h.concurrent.ties, h.concurrent.inv),
        (16, 0, 2)
    );
    assert_eq!(
        c.error,
        Some(Error {
            sum: 8000,
            p95: 4000,
            max: 4000
        })
    );
    assert_eq!(
        h.error,
        Some(Error {
            sum: 5000,
            p95: 3000,
            max: 3000
        })
    );
    assert_eq!(l.error, None);
    assert_eq!(order(&t, Method::Corrected), [2, 3, 0, 1, 4, 5, 6, 7]);
    assert_eq!(order(&t, Method::Lamport), [0, 1, 2, 5, 3, 6, 4, 7]);
    assert_eq!(order(&t, Method::Hlc), [0, 2, 3, 1, 4, 5, 6, 7]);
}
#[test]
fn negative_jump_during_reply() {
    let t = fixture("step");
    let s = stamp(&t);
    let [r, c, _, h, _] = assess(&t, &s);
    assert_eq!(r, c);
    assert_eq!(s[2].raw, -27000);
    assert_eq!(s[2].hlc, (12000, 1));
    assert_eq!((r.locals.inv, r.messages.inv, r.causal.inv), (1, 0, 2));
    assert_eq!(r.error.unwrap().sum, 40000);
    assert_eq!(h.error.unwrap().sum, 1000);
}

#[test]
fn exact_equality_reverses_after_node_tiebreak() {
    let t = fixture("tie");
    let s = stamp(&t);
    assert_eq!(s[1].raw_hlc, (10000, 1));
    assert_eq!(order(&t, Method::Raw), [1, 0, 2, 3]);
    let [r, c, _, _, _] = assess(&t, &s);
    assert_eq!(
        r.messages,
        Counts {
            total: 2,
            inv: 1,
            ties: 1
        }
    );
    assert_eq!(c.causal.inv, 0);
    assert_eq!(c.error.unwrap().sum, 0);
}
#[test]
fn counters_merge_reset_and_negative_start() {
    assert_eq!(hybrid(-9, None, None), (-9, 0));
    assert_eq!(hybrid(9, Some((9, 4)), Some((9, 11))), (9, 12));
    assert_eq!(hybrid(9, Some((9, 11)), Some((9, 4))), (9, 12));
    assert_eq!(hybrid(10, Some((9, 10)), Some((9, 20))), (10, 0));
    assert_eq!(hybrid(0, Some((7, 5)), Some((8, 1))), (8, 2));
    assert_eq!(hybrid(0, Some((7, 5)), Some((6, 10))), (7, 6));
}
#[test]
fn equal_true_times_do_not_enter_concurrent_disagreements() {
    let mut t = fixture("twin");
    t.events[1].t = t.events[0].t;
    let [r, _, l, _, _] = assess(&t, &stamp(&t));
    assert_eq!(r.concurrent.ties, 1);
    assert_eq!(r.distinct, 15);
    assert_eq!(l.distinct, 15);
}
#[test]
fn skew_calibration_and_latency_are_paired() {
    let f = Factors {
        seed: 9,
        skew: 60,
        drift: 0,
        cal: 8,
        link: 8,
        burst: 8,
        step: 0,
    };
    let p = run(f);
    let n = run(Factors { cal: -8, ..f });
    let z = run(Factors { cal: 0, ..f });
    let q = run(Factors {
        cal: 0,
        link: 0,
        ..f
    });
    assert_eq!(p.events, n.events);
    assert_eq!(p.events, z.events);
    let (sp, sn, sz) = (stamp(&p), stamp(&n), stamp(&z));
    for (i, e) in p.events.iter().enumerate() {
        assert_eq!(sp[i].raw, sn[i].raw);
        assert_eq!(sp[i].corrected + sn[i].corrected, 2 * e.t);
        assert_eq!(sz[i].corrected, e.t);
        let same = q
            .events
            .iter()
            .find(|x| x.tx == e.tx && x.phase == e.phase)
            .unwrap();
        let delta = if e.phase == 0 || e.phase == 3 {
            0
        } else {
            8000
        };
        assert_eq!(same.t.abs_diff(e.t), delta);
    }
    let result = assess(&z, &sz);
    assert_eq!(result[1].causal.inv, 0);
    assert_eq!(result[1].error.unwrap().max, 0);
}
#[test]
fn targeted_step_has_opposite_local_effects() {
    let f = Factors {
        seed: 5,
        skew: 12,
        drift: 500,
        cal: -8,
        link: 8,
        burst: 8,
        step: 40,
    };
    let p = run(f);
    let n = run(Factors { step: -40, ..f });
    assert_eq!(p.events, n.events);
    let pos = assess(&p, &stamp(&p));
    let neg = assess(&n, &stamp(&n));
    for k in 0..2 {
        assert_eq!(pos[k].locals.inv, 0);
        assert_eq!(neg[k].locals.inv, 1);
    }
}
#[test]
fn hand_graph_matches_closure_and_vectors_across_three_words() {
    let t = run(Factors {
        seed: 13,
        burst: 8,
        ..Factors::default()
    });
    let sets = closure(&t);
    for i in 0..192 {
        let mut visible = [false; 192];
        for (j, e) in t.events.iter().enumerate() {
            visible[j] = [e.local, e.msg]
                .into_iter()
                .flatten()
                .any(|p| p == i || visible[p]);
            assert_eq!(reaches(&sets, i, j), visible[j]);
        }
    }
    assess(&t, &stamp(&t));
}

#[test]
fn all_interleavings_of_two_chains_under_81_clock_assignments() {
    // C(8,4) topological interleavings. Relative time can vary with no DAG change.
    let mut runs = 0;
    for mask in 0u32..256 {
        if mask.count_ones() != 4 {
            continue;
        }
        let mut t = fixture("twin");
        let old = t.events.clone();
        t.events.clear();
        let mut next = [0usize; 2];
        let mut mapping = [0usize; 8];
        for i in 0..8 {
            let tx = ((mask >> i) & 1) as usize;
            let mut e = *old
                .iter()
                .find(|e| e.tx == tx && e.phase == next[tx])
                .unwrap();
            let old_id = old.iter().position(|&x| x == e).unwrap();
            next[tx] += 1;
            e.t = (i as i64 + 1) * 1000;
            e.local = e.local.map(|p| mapping[p]);
            e.msg = e.msg.map(|p| mapping[p]);
            mapping[old_id] = i;
            t.events.push(e);
        }
        for mut settings in 0..81 {
            for c in &mut t.clocks {
                c.offset = (settings % 3 - 1) * 6000;
                settings /= 3;
            }
            let s = stamp(&t);
            let scores = assess(&t, &s);
            for (m, a) in METHODS.iter().zip(scores) {
                let list = order(&t, *m);
                let mut causal = 0;
                let mut concurrent = 0;
                for (j, &v) in list.iter().enumerate() {
                    for &u in &list[..j] {
                        if u > v {
                            if t.events[u].tx == t.events[v].tx {
                                causal += 1;
                            } else {
                                concurrent += 1;
                            }
                        }
                    }
                }
                assert_eq!(
                    (
                        a.causal.total,
                        a.causal.inv,
                        a.concurrent.total,
                        a.concurrent.inv
                    ),
                    (12, causal, 16, concurrent)
                );
            }
            runs += 1;
        }
    }
    assert_eq!(runs, 5670);
}

#[test]
fn disjoint_and_fixed_partitions() {
    let specs = design();
    assert_eq!(specs.len(), 7827);
    let ids: std::collections::BTreeSet<_> = specs.iter().map(|s| &s.name).collect();
    assert_eq!(ids.len(), specs.len());
    for (i, s) in specs.iter().enumerate().skip(3) {
        let (start, base, size) = match s.split {
            "development" => (3, 1, 324),
            "fresh" => (5187, 1001, 324),
            "shifted" => (7779, 2001, 6),
            _ => unreachable!(),
        };
        assert_eq!(s.factors.seed, base + ((i - start) / size) as u64);
    }
}
