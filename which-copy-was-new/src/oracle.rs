//! Independent insert/delete distance and optimal-localization oracle.
//! All positions are zero-based. Inputs contain visible line values only.

#[derive(Debug, PartialEq, Eq)]
pub struct Oracle {
    pub cost: usize,
    pub edges: usize,
    pub unique: bool,
    pub forced_old: Vec<usize>,
    pub forced_new: Vec<usize>,
}

pub fn inspect(a: &[u16], b: &[u16]) -> Oracle {
    let (n, m) = (a.len(), b.len());
    let w = m + 1;
    // p[i,j] transforms a[..i] into b[..j].
    let mut p = vec![0usize; (n + 1) * w];
    for j in 0..=m {
        p[j] = j;
    }
    for i in 1..=n {
        p[i * w] = i;
        for j in 1..=m {
            let k = i * w + j;
            let mut d = 1 + p[k - w].min(p[k - 1]);
            if a[i - 1] == b[j - 1] {
                d = d.min(p[k - w - 1]);
            }
            p[k] = d;
        }
    }

    let cost = p[n * w + m];
    let matches = (n + m - cost) / 2;
    let mut edges = 0usize;
    let mut old_possible = vec![false; n];
    let mut new_possible = vec![false; m];

    // At each iteration next[j] transforms a[i+1..] into b[j..].
    let mut next: Vec<usize> = (0..=m).rev().collect();
    let mut here = vec![0usize; w];
    for i in (0..n).rev() {
        here[m] = n - i;
        for j in (0..m).rev() {
            let mut d = 1 + next[j].min(here[j + 1]);
            if a[i] == b[j] {
                d = d.min(next[j + 1]);
                if p[i * w + j] + next[j + 1] == cost {
                    edges += 1;
                    old_possible[i] = true;
                    new_possible[j] = true;
                }
            }
            here[j] = d;
        }
        std::mem::swap(&mut here, &mut next);
    }
    assert_eq!(next[0], cost);
    assert!(edges >= matches);
    Oracle {
        cost,
        edges,
        unique: edges == matches,
        forced_old: (0..n).filter(|&i| !old_possible[i]).collect(),
        forced_new: (0..m).filter(|&j| !new_possible[j]).collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    // Enumerate edit paths and deduplicate by localization.
    struct Search<'a> {
        a: &'a [u16],
        b: &'a [u16],
        best: usize,
        winners: BTreeSet<(u64, u64)>,
    }

    impl Search<'_> {
        fn visit(&mut self, i: usize, j: usize, del: u64, ins: u64) {
            let cost = (del.count_ones() + ins.count_ones()) as usize;
            if cost > self.best {
                return;
            }
            if i == self.a.len() && j == self.b.len() {
                if cost < self.best {
                    self.best = cost;
                    self.winners.clear();
                }
                self.winners.insert((del, ins));
                return;
            }
            if i < self.a.len() && j < self.b.len() && self.a[i] == self.b[j] {
                self.visit(i + 1, j + 1, del, ins);
            }
            // Even equal lines may be skipped in an alternative optimum.
            if i < self.a.len() {
                self.visit(i + 1, j, del | (1u64 << i), ins);
            }
            if j < self.b.len() {
                self.visit(i, j + 1, del, ins | (1u64 << j));
            }
        }
    }

    fn brute(a: &[u16], b: &[u16]) -> Oracle {
        assert!(a.len() <= 64 && b.len() <= 64);
        let mut s = Search {
            a,
            b,
            best: usize::MAX,
            winners: BTreeSet::new(),
        };
        s.visit(0, 0, 0, 0);
        assert!(!s.winners.is_empty());
        let mut edges = BTreeSet::new();
        for &(del, ins) in &s.winners {
            let old = (0..a.len()).filter(|&i| del & (1u64 << i) == 0);
            let new = (0..b.len()).filter(|&j| ins & (1u64 << j) == 0);
            edges.extend(old.zip(new));
        }
        Oracle {
            cost: s.best,
            edges: edges.len(),
            unique: s.winners.len() == 1,
            forced_old: (0..a.len())
                .filter(|&i| s.winners.iter().all(|&(d, _)| d & (1u64 << i) != 0))
                .collect(),
            forced_new: (0..b.len())
                .filter(|&j| s.winners.iter().all(|&(_, t)| t & (1u64 << j) != 0))
                .collect(),
        }
    }

    #[test]
    fn all_binary_pairs_through_five_lines() {
        let mut words: Vec<Vec<u16>> = Vec::new();
        for n in 0..=5 {
            for code in 0..(1usize << n) {
                words.push((0..n).map(|i| ((code >> i) & 1) as u16).collect());
            }
        }
        assert_eq!(words.len(), 63);
        for a in &words {
            for b in &words {
                assert_eq!(inspect(a, b), brute(a, b), "a={a:?}, b={b:?}");
            }
        }
    }

    #[test]
    fn exact_fixtures() {
        let check = |a: &[u16], b: &[u16], cost, edges, unique, old: &[usize], new: &[usize]| {
            assert_eq!(
                inspect(a, b),
                Oracle {
                    cost,
                    edges,
                    unique,
                    forced_old: old.to_vec(),
                    forced_new: new.to_vec()
                },
                "a={a:?}, b={b:?}"
            );
        };
        check(&[], &[], 0, 0, true, &[], &[]);
        check(&[], &[1, 2], 2, 0, true, &[], &[0, 1]);
        check(&[3], &[4], 2, 0, true, &[0], &[0]);
        check(&[1, 1], &[1, 1], 0, 2, true, &[], &[]);
        check(&[1, 1], &[1], 1, 2, false, &[], &[]);
        check(&[1], &[1, 1], 1, 2, false, &[], &[]);
        check(&[1, 2], &[2, 1], 2, 2, false, &[], &[]);
        check(&[9, 1, 1], &[1, 1, 9], 2, 2, true, &[0], &[2]);
        check(&[9, 1, 1, 8], &[7, 1, 8], 3, 3, false, &[0], &[0]);
    }
}
