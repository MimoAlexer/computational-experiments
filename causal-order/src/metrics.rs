//! Every unordered pair is evaluated exactly once, independent of sort method.
use crate::model::{Hybrid, Stamp, Trace, Vector, MAX_EVENTS};
use std::cmp::Ordering;

#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Method {
    Raw,
    Corrected,
    Lamport,
    Hlc,
    RawHlc,
}
pub const METHODS: [Method; 5] = [
    Method::Raw,
    Method::Corrected,
    Method::Lamport,
    Method::Hlc,
    Method::RawHlc,
];
impl Method {
    pub fn label(self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::Corrected => "corrected",
            Self::Lamport => "lamport",
            Self::Hlc => "hlc",
            Self::RawHlc => "raw_hlc",
        }
    }
    pub fn key(self, s: &Stamp) -> Hybrid {
        match self {
            Self::Raw => (s.raw, 0),
            Self::Corrected => (s.corrected, 0),
            Self::Lamport => (s.lamport.into(), 0),
            Self::Hlc => s.hlc,
            Self::RawHlc => s.raw_hlc,
        }
    }
}

#[derive(Debug, Default, Copy, Clone, PartialEq, Eq)]
pub struct Counts {
    pub total: u64,
    pub inv: u64,
    pub ties: u64,
}
impl Counts {
    fn add(&mut self, inv: bool, tie: bool) {
        self.total += 1;
        self.inv += u64::from(inv);
        self.ties += u64::from(tie);
    }
}
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq)]
pub struct Error {
    pub sum: u64,
    pub p95: u64,
    pub max: u64,
}
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq)]
pub struct Metrics {
    pub causal: Counts,
    pub messages: Counts,
    pub locals: Counts,
    pub concurrent: Counts,
    pub distinct: u64,
    pub error: Option<Error>,
}

const WORDS: usize = (MAX_EVENTS + 63) / 64;
pub type Set = [u64; WORDS];
pub fn reaches(ancestors: &[Set], from: usize, to: usize) -> bool {
    ancestors[to][from / 64] & (1u64 << (from % 64)) != 0
}

/// A graph traversal, without any access to clock stamps or vector counters.
pub fn closure(trace: &Trace) -> Vec<Set> {
    let mut ancestors = vec![[0; WORDS]; trace.events.len()];
    for (i, e) in trace.events.iter().enumerate() {
        for p in [e.local, e.msg].into_iter().flatten() {
            assert!(p < i && trace.events[p].t <= e.t);
            for w in 0..WORDS {
                ancestors[i][w] |= ancestors[p][w];
            }
            ancestors[i][p / 64] |= 1u64 << (p % 64);
        }
    }
    ancestors
}

fn precedes(x: Vector, y: Vector) -> bool {
    x != y && x.iter().zip(y).all(|(&a, b)| a <= b)
}

pub fn assess(trace: &Trace, stamps: &[Stamp]) -> [Metrics; 5] {
    let n = trace.events.len();
    assert_eq!(n, stamps.len());
    let ancestors = closure(trace);
    let mut scores = [Metrics::default(); 5];
    let keys: Vec<[Hybrid; 5]> = stamps.iter().map(|s| METHODS.map(|m| m.key(s))).collect();
    for (k, method) in METHODS.iter().enumerate() {
        if *method == Method::Lamport {
            continue;
        }
        let mut err: Vec<u64> = trace
            .events
            .iter()
            .zip(&keys)
            .map(|(e, key)| e.t.abs_diff(key[k].0))
            .collect();
        err.sort_unstable();
        scores[k].error = Some(Error {
            sum: err.iter().sum(),
            p95: err[(95 * n - 1) / 100],
            max: err[n - 1],
        });
    }
    for (j, b) in trace.events.iter().enumerate() {
        for (i, a) in trace.events[..j].iter().enumerate() {
            let causal = reaches(&ancestors, i, j);
            assert_eq!(
                precedes(stamps[i].vector, stamps[j].vector),
                causal,
                "vector {i} to {j}"
            );
            assert!(
                !precedes(stamps[j].vector, stamps[i].vector),
                "reverse vector {j} to {i}"
            );
            let local = b.local == Some(i);
            let message = b.msg == Some(i);
            let time_diff = a.t != b.t;
            let tie_reversed = (a.node, a.seq) > (b.node, b.seq);
            for (k, score) in scores.iter_mut().enumerate() {
                let cmp = keys[i][k].cmp(&keys[j][k]);
                let tie = cmp == Ordering::Equal;
                let reversed = cmp == Ordering::Greater || (tie && tie_reversed);
                if causal {
                    score.causal.add(reversed, tie);
                    if local {
                        score.locals.add(reversed, tie);
                    }
                    if message {
                        score.messages.add(reversed, tie);
                        // Check the residual-error threshold even on the equality boundary.
                        if k < 2 {
                            let difference = (keys[i][k].0 - a.t) - (keys[j][k].0 - b.t);
                            assert_eq!(cmp, difference.cmp(&(b.t - a.t)));
                        }
                    }
                } else {
                    score.concurrent.add(time_diff && reversed, tie);
                    score.distinct += u64::from(time_diff);
                }
            }
        }
    }
    for (k, m) in scores.iter().enumerate() {
        assert_eq!(
            m.causal.total + m.concurrent.total,
            (n * (n - 1) / 2) as u64
        );
        assert_eq!(m.messages.total, n as u64 / 2);
        if k >= 2 {
            assert_eq!(
                (m.causal.inv, m.causal.ties),
                (0, 0),
                "unexpected logical failure for {:?}",
                METHODS[k]
            );
        }
    }
    scores
}
