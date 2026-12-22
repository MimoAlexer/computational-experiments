//! Replay blind to the target. A match copies the next old line.
//! The serialized tape uses the separate new-side file for inserted literals.
use crate::diff::{Op, Op::*};

#[derive(Debug, PartialEq, Eq)]
pub struct Changes {
    pub old: Vec<usize>,
    pub new: Vec<usize>,
    pub hunks: usize,
}
impl Changes {
    pub fn cost(&self) -> usize {
        self.old.len() + self.new.len()
    }
}

pub fn replay(a: &[u16], patch: &[Op]) -> (Vec<u16>, Changes) {
    let mut output = Vec::new();
    let mut c = Changes {
        old: Vec::new(),
        new: Vec::new(),
        hunks: 0,
    };
    let (mut i, mut editing) = (0, false);
    for &op in patch {
        if op != Keep && !editing {
            c.hunks += 1;
        }
        editing = op != Keep;
        match op {
            Keep => {
                output.push(a[i]);
                i += 1;
            }
            Drop => {
                assert!(i < a.len());
                c.old.push(i);
                i += 1;
            }
            Add(value) => {
                c.new.push(output.len());
                output.push(value);
            }
        }
    }
    assert_eq!(i, a.len(), "patch did not consume input");
    (output, c)
}

pub fn checked(a: &[u16], b: &[u16], patch: &[Op]) -> Changes {
    let (out, c) = replay(a, patch);
    assert_eq!(out, b, "replay mismatch");
    c
}

pub fn intersection(pred: &[usize], truth: &[usize]) -> usize {
    pred.iter()
        .filter(|i| truth.binary_search(i).is_ok())
        .count()
}
