//! Deterministic sets of paired interventions. "side" is the padded matrix.
use crate::transpose::{Layout, Scan};
pub const WAYS: [usize; 5] = [1, 2, 4, 8, 16];
pub const PHASES: [usize; 6] = [0, 1, 8, 16, 112, 496];
pub const SHORT: usize = 96;
pub const MAX_PAD: usize = 16;
#[derive(Clone, Copy, Debug)]
pub struct Job {
    pub a: bool,
    pub n: usize,
    pub p: usize,
    pub phase: usize,
    pub scan: Scan,
    pub broad: bool,
    pub dense: bool,
}
impl Job {
    pub fn side(self) -> &'static str {
        if self.a {
            "A"
        } else {
            "B"
        }
    }
    pub fn layout(self, p: usize) -> Layout {
        if self.a {
            Layout {
                rows: SHORT,
                cols: self.n,
                pa: p,
                pb: 0,
                phase: self.phase,
            }
        } else {
            Layout {
                rows: self.n,
                cols: SHORT,
                pa: 0,
                pb: p,
                phase: self.phase,
            }
        }
    }
    pub fn key(self) -> String {
        format!(
            "{},{},{},{},{},{}",
            self.side(),
            self.n,
            self.p,
            self.phase,
            self.scan.order(),
            self.scan.tile
        )
    }
}
pub const KEY: &str = "side,n,pad,phase,order,tile";

pub fn model_jobs() -> Vec<Job> {
    let mut out = Vec::new();
    for a in [false, true] {
        for n in 112usize..=1040 {
            let broad_n = [128, 256, 512, 1024]
                .into_iter()
                .any(|x| matches!(n.abs_diff(x), 0 | 1 | 4 | 8 | 16));
            let dense_n = (480..=544).contains(&n);
            if !(broad_n || dense_n) {
                continue;
            }
            for phase in PHASES {
                for row in [true, false] {
                    for tile in [0, 8, 16, 32, 64] {
                        for p in 0..=MAX_PAD {
                            let broad = broad_n && matches!(p, 0 | 1 | 2 | 4 | 8 | 16);
                            let dense = dense_n && row != a;
                            if broad || dense {
                                out.push(Job {
                                    a,
                                    n,
                                    p,
                                    phase,
                                    scan: Scan { row, tile },
                                    broad,
                                    dense,
                                });
                            }
                        }
                    }
                }
            }
        }
    }
    out
}
pub fn native_jobs() -> Vec<Job> {
    let mut out = Vec::new();
    for a in [false, true] {
        for n in [256, 496, 512, 1024] {
            for p in [0, 1, 16] {
                if p == 0 && n != 512 {
                    continue;
                }
                for phase in [0, 8] {
                    for row in [true, false] {
                        for tile in [0, 16] {
                            out.push(Job {
                                a,
                                n,
                                p,
                                phase,
                                scan: Scan { row, tile },
                                broad: true,
                                dense: false,
                            });
                        }
                    }
                }
            }
        }
    }
    out
}
#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    #[test]
    fn grid_cardinality_and_uniqueness() {
        let jobs = model_jobs();
        assert_eq!(jobs.iter().filter(|j| j.broad).count() * WAYS.len(), 129600);
        assert_eq!(jobs.iter().filter(|j| j.dense).count(), 66300);
        assert_eq!(jobs.len(), 88980);
        let set = jobs.iter().map(|j| j.key()).collect::<HashSet<_>>();
        assert_eq!(set.len(), jobs.len());
        let native = native_jobs();
        assert_eq!(native.len(), 144);
        assert_eq!(native.iter().filter(|j| j.p == 0).count(), 16);
        for job in native {
            assert!(set.contains(&job.key()));
        }
    }
}
