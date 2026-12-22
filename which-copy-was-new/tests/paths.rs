use same_line::{
    check::{checked, replay},
    diff::{tape, Op, METHODS},
    oracle::inspect,
    source::{run, widths},
};

// Independently evaluate context with explicit start and end symbols and
// enumerate retained-position subsets, not dynamic-programming decisions.
fn padded(s: &[u16]) -> Vec<i32> {
    std::iter::once(-1)
        .chain(s.iter().map(|&v| i32::from(v)))
        .chain(std::iter::once(-2))
        .collect()
}
fn value(a: &[i32], b: &[i32], i: usize, j: usize) -> usize {
    usize::from(a[i] == b[j]) + usize::from(a[i + 2] == b[j + 2])
}
fn enumerate_context(a: &[u16], b: &[u16]) -> (usize, usize) {
    let (x, y) = (padded(a), padded(b));
    let mut best = (0, 0);
    for p in 0u32..(1 << a.len()) {
        if (p.count_ones() as usize) < best.0 {
            continue;
        }
        for q in 0u32..(1 << b.len()) {
            if p.count_ones() != q.count_ones() {
                continue;
            }
            let (mut l, mut r) = (p, q);
            let mut bonus = 0;
            while l > 0 {
                let (i, j) = (l.trailing_zeros() as usize, r.trailing_zeros() as usize);
                if a[i] != b[j] {
                    break;
                }
                bonus += value(&x, &y, i, j);
                l &= l - 1;
                r &= r - 1;
            }
            if l == 0 {
                best = best.max((p.count_ones() as usize, bonus));
            }
        }
    }
    best
}
fn quality(a: &[u16], b: &[u16], patch: &[Op]) -> (usize, usize) {
    let (x, y) = (padded(a), padded(b));
    let (mut i, mut j, mut matches, mut bonus) = (0, 0, 0, 0);
    for &op in patch {
        match op {
            Op::Keep => {
                matches += 1;
                bonus += value(&x, &y, i, j);
                i += 1;
                j += 1;
            }
            Op::Add(_) => j += 1,
            Op::Drop => i += 1,
        }
    }
    (matches, bonus)
}

#[test]
fn all_binary_pairs_through_six_lines() {
    let mut words: Vec<Vec<u16>> = Vec::new();
    for n in 0..=6 {
        for mask in 0..(1usize << n) {
            words.push((0..n).map(|i| ((mask >> i) & 1) as u16).collect());
        }
    }
    assert_eq!(words.len() * words.len(), 16129);
    for a in &words {
        for b in &words {
            let o = inspect(a, b);
            let optimum = enumerate_context(a, b);
            assert_eq!(a.len() + b.len() - 2 * optimum.0, o.cost);
            for (method, solve) in METHODS {
                let patch = solve(a, b);
                let actual = checked(a, b, &patch);
                assert!(actual.cost() >= o.cost);
                if method != "patience" {
                    assert_eq!(actual.cost(), o.cost, "{method}: {a:?}, {b:?}");
                }
                if method == "context" {
                    assert_eq!(quality(a, b, &patch), optimum);
                }
                if actual.cost() == o.cost {
                    assert!(o.forced_old.iter().all(|i| actual.old.contains(i)));
                    assert!(o.forced_new.iter().all(|i| actual.new.contains(i)));
                    if o.unique {
                        assert_eq!(o.forced_old, actual.old);
                        assert_eq!(o.forced_new, actual.new);
                    }
                }
                // Changing numeric token order cannot change decisions.
                let x: Vec<_> = a.iter().map(|v| u16::MAX - v).collect();
                let y: Vec<_> = b.iter().map(|v| u16::MAX - v).collect();
                assert_eq!(tape(&patch), tape(&solve(&x, &y)));
            }
        }
    }
}

#[test]
fn exact_tapes_and_hunks() {
    let check = |a: &[u16], b: &[u16], expected: [&str; 3], hunks: [usize; 3]| {
        for ((method, solve), (t, h)) in METHODS.into_iter().zip(expected.into_iter().zip(hunks)) {
            let p = solve(a, b);
            assert_eq!(tape(&p), t, "{method} with {a:?} -> {b:?}");
            assert_eq!(checked(a, b, &p).hunks, h);
        }
    };
    check(&[], &[], [""; 3], [0; 3]);
    check(&[1, 1], &[1], ["=-"; 3], [1; 3]);
    check(&[1], &[1, 1], ["=+"; 3], [1; 3]);
    check(&[1, 1], &[1, 1, 1], ["==+", "==+", "=+="], [1; 3]);
    check(&[1, 1, 1], &[1, 1], ["==-", "==-", "=-="], [1; 3]);
    check(&[1, 2], &[2, 1], ["-=+"; 3], [2; 3]);
    check(&[9, 1, 1], &[1, 1, 9], ["-==+", "++=--", "-==+"], [2; 3]);
    check(&[1], &[3], ["-+"; 3], [1; 3]);
    let (out, c) = replay(&[1, 2], &[Op::Drop, Op::Add(4), Op::Keep, Op::Add(5)]);
    assert_eq!(out, [4, 2, 5]);
    assert_eq!((c.old, c.new, c.hunks), (vec![0], vec![0, 2], 2));
}

#[test]
fn every_deletion_and_both_directions_of_every_adjacent_copy() {
    let docs: Vec<Vec<u16>> = vec![
        vec![1],
        vec![0, 0],
        vec![5; 64],
        (0..64).map(|i| i / 2).collect(),
        (0..64).collect(),
        vec![1, 2, 2, 1, 1, 1, 0, 4, 4, 4, 4, 0, 0, 0, 1],
    ];
    for a in docs {
        let runs = widths(&a);
        let r = runs.len();
        let s = runs.iter().filter(|&&x| x == 1).count();
        for (method, solve) in METHODS {
            let (mut del, mut dup, mut edge) = (0, 0, 0);
            for i in 0..a.len() {
                let (l, h) = run(&a, i);
                let mut b = a.clone();
                b.remove(i);
                let c = checked(&a, &b, &solve(&a, &b));
                assert_eq!(c.cost(), 1);
                del += usize::from(c.old == [i]);
                for gap in [i, i + 1] {
                    let mut b = a.clone();
                    b.insert(gap, a[i]);
                    let c = checked(&a, &b, &solve(&a, &b));
                    assert_eq!(c.cost(), 1);
                    dup += usize::from(c.new == [gap]);
                    if method == "context" && h - l > 1 {
                        assert!(l < c.new[0] && c.new[0] < h);
                    } else {
                        assert_eq!(c.new, [h]);
                    }
                }
                for gap in [l, h] {
                    let mut b = a.clone();
                    b.insert(gap, a[i]);
                    let c = checked(&a, &b, &solve(&a, &b));
                    edge += usize::from(c.new == [gap]);
                }
            }
            assert_eq!(del, r);
            assert_eq!(dup, if method == "context" { 2 * r - s } else { r });
            assert_eq!(edge, if method == "context" { s } else { a.len() });
        }
    }
}

#[test]
#[should_panic(expected = "replay mismatch")]
fn reject_wrong_literal() {
    checked(&[1], &[2], &[Op::Drop, Op::Add(1)]);
}

#[test]
#[should_panic(expected = "patch did not consume input")]
fn reject_unconsumed_input() {
    checked(&[1], &[], &[]);
}
