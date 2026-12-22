//! Experiment grid and machine-readable output.
use crate::csv;
use crate::data::{Distribution as D, Order, Sample, Spec, ALL_ORDERS};
use crate::kernels::{self as k, Tree, TREES};
use crate::{structural, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::Path;

pub const MAP_P: &[u32] = &[
    0, 8, 12, 16, 18, 20, 22, 23, 24, 25, 26, 27, 28, 30, 32, 34, 36, 38, 40, 41, 42, 43, 44, 45,
    46, 47, 48, 49, 50, 51, 52, 53, 54, 56,
];
pub const CHECK_P: &[u32] = &[
    0, 22, 24, 26, 28, 32, 38, 42, 46, 48, 50, 52, 53, 54, 55, 56,
];
const TWO: &[Order] = &[Order::Given, Order::Ascending];
const CHUNKS: &[usize] = &[1, 16, 64, 257];

#[derive(Clone, Debug)]
pub struct Plan {
    pub suite: &'static str,
    pub spec: Spec,
    pub orders: Vec<Order>,
    pub chunks: Vec<usize>,
}
impl Plan {
    pub fn new(suite: &'static str, spec: Spec, orders: &[Order], chunks: &[usize]) -> Self {
        Self {
            suite,
            spec,
            orders: orders.to_vec(),
            chunks: chunks.to_vec(),
        }
    }
    fn validate(&self) -> Result<()> {
        self.spec.validate()?;
        if self.orders.is_empty() || self.chunks.is_empty() {
            return Err("supply orders and chunks".into());
        }
        if self.chunks.iter().any(|&c| !(1..=65536).contains(&c)) {
            return Err("chunks must be 1..65536".into());
        }
        if self
            .orders
            .iter()
            .enumerate()
            .any(|(i, o)| self.orders[..i].contains(o))
            || self
                .chunks
                .iter()
                .enumerate()
                .any(|(i, c)| self.chunks[..i].contains(c))
        {
            return Err("duplicate order or chunk".into());
        }
        Ok(())
    }
}

pub fn grid() -> Vec<Plan> {
    let mut plans = Vec::new();
    for (suite, dist, n, scale, base_q, first, grid) in [
        ("map", D::Uniform, 4096, 0, 6, 10001, MAP_P),
        ("cross", D::Triangular, 4093, -7, -5, 20001, CHECK_P),
    ] {
        for seed in first..first + 16 {
            for &p in grid {
                let spec = Spec {
                    dist,
                    seed,
                    n,
                    p,
                    scale,
                    base_q: if p == 0 { 0 } else { base_q },
                };
                plans.push(Plan::new(suite, spec, &ALL_ORDERS, CHUNKS));
            }
        }
    }
    for seed in 10001..=10008 {
        let base = Spec {
            dist: D::Uniform,
            seed,
            n: 4096,
            p: 38,
            scale: 0,
            base_q: 6,
        };
        for p in [26, 38, 48, 52] {
            for exp in 4..=16 {
                let n = 1usize << exp;
                let chunks: &[usize] = if n >= 64 { &[1, 64] } else { &[1] };
                plans.push(Plan::new("prefix", Spec { n, p, ..base }, TWO, chunks));
            }
        }
        for scale in (-12..=12).step_by(3) {
            plans.push(Plan::new(
                "spread",
                Spec {
                    p: (38 - scale) as u32,
                    scale,
                    ..base
                },
                TWO,
                CHUNKS,
            ));
        }
        for scale in [-12, 12] {
            plans.push(Plan::new("rescale", Spec { scale, ..base }, TWO, CHUNKS));
        }
    }
    let lengths = (1..=16)
        .map(|e| 1usize << e)
        .chain(4088..=4104)
        .collect::<BTreeSet<_>>();
    for dist in [D::Rare1, D::Rare2, D::Alternating] {
        for &n in &lengths {
            if dist == D::Alternating && !n.is_power_of_two() {
                continue;
            }
            let spec = Spec {
                dist,
                n,
                seed: 0,
                p: 42,
                scale: 10,
                base_q: 4,
            };
            let chunks = [1, 2, 4, 16, 64, 257]
                .into_iter()
                .filter(|c| *c <= n)
                .collect::<Vec<_>>();
            let suite = if dist == D::Alternating {
                "alternating"
            } else {
                "rare"
            };
            plans.push(Plan::new(suite, spec, TWO, &chunks));
        }
    }
    plans
}

#[derive(Debug, Clone, Copy)]
pub struct Estimate {
    pub method: &'static str,
    pub chunk: usize,
    pub tree: &'static str,
    pub value: f64,
}
impl Estimate {
    pub fn status(self, truth_zero: bool) -> &'static str {
        match (self.value, truth_zero) {
            (v, _) if !v.is_finite() => "nonfinite",
            (v, _) if v < 0.0 => "negative",
            (0.0, false) => "false_zero",
            (0.0, true) => "true_zero",
            (_, true) => "false_positive",
            _ => "positive",
        }
    }
}

pub fn estimates(x: &[f64], chunks: &[usize]) -> Vec<Estimate> {
    let mut result = Vec::with_capacity(5 + 6 * chunks.len());
    for (method, value) in [
        ("raw", k::raw(x)),
        ("two_pass", k::two_pass::<false>(x)),
        ("corrected", k::two_pass::<true>(x)),
        ("welford", k::welford(x, 0.0).variance()),
        ("shifted", k::welford(x, x[0]).variance()),
    ] {
        result.push(Estimate {
            method,
            chunk: 0,
            tree: "none",
            value,
        });
    }
    for &chunk in chunks {
        for (method, origin) in [("chan", 0.0), ("chan_shift", x[0])] {
            let nodes = k::leaves(x, chunk, origin);
            for tree in TREES {
                let state = k::reduce(&nodes, tree);
                assert_eq!(state.n, x.len());
                result.push(Estimate {
                    method,
                    chunk,
                    tree: tree.label(),
                    value: state.variance(),
                });
            }
        }
    }
    result
}

/// Store the longest necessary prefix for each random stream. A rare-endpoint
/// sequence changes with length, so it has its own stream per length.
fn stream_key(spec: Spec) -> (D, u64, usize) {
    let n = match spec.dist {
        D::Rare1 | D::Rare2 => spec.n,
        _ => 0,
    };
    (spec.dist, spec.seed, n)
}
fn streams(dir: &Path, plans: &[Plan]) -> Result<BTreeMap<(D, u64, usize), usize>> {
    let mut longest: BTreeMap<_, Spec> = BTreeMap::new();
    for plan in plans {
        let s = plan.spec;
        let prior = longest.entry(stream_key(s)).or_insert(s);
        prior.n = prior.n.max(s.n);
    }
    let mut out = csv(&dir.join("streams.csv"), "stream,dist,seed,n,start,ticks")?;
    let mut ids = BTreeMap::new();
    for (i, (key, s)) in longest.into_iter().enumerate() {
        let id = i + 1;
        ids.insert(key, id);
        for (j, block) in s.ticks().chunks(256).enumerate() {
            write!(
                out,
                "{id},{},{},{},{},{}",
                s.dist.label(),
                s.seed,
                s.n,
                j * 256,
                block[0]
            )?;
            for t in &block[1..] {
                write!(out, " {t}")?;
            }
            writeln!(out)?;
        }
    }
    out.flush()?;
    Ok(ids)
}

fn explicit_inputs(dir: &Path, s: &Sample) -> Result<()> {
    let mut out = csv(
        &dir.join("inputs.csv"),
        "index,latent_tick,stored_tick,value,bits",
    )?;
    for i in 0..s.spec.n {
        writeln!(
            out,
            "{i},{},{},{:.17e},{:016x}",
            s.latent[i],
            s.stored[i],
            s.x[i],
            s.x[i].to_bits()
        )?;
    }
    out.flush()?;
    Ok(())
}

pub fn run(dir: &Path, plans: &[Plan], extras: bool) -> Result<()> {
    if plans.is_empty() {
        return Err("no plans".into());
    }
    for p in plans {
        p.validate()?;
    }
    if dir.exists() {
        return Err(format!(
            "{} already exists. Choose a fresh output directory.",
            dir.display()
        )
        .into());
    }
    std::fs::create_dir_all(dir)?;
    let ids = streams(dir, plans)?;
    let mut cases=csv(&dir.join("cases.csv"),"id,suite,dist,seed,n,p,scale,base_q,latent_num,stored_num,changed,stream,min_tick,max_tick,range_bound,orders,chunks")?;
    let mut values = csv(
        &dir.join("estimates.csv"),
        "id,order,method,chunk,tree,bits,estimate,status,above_bound",
    )?;
    let mut count = 0;
    for (index, plan) in plans.iter().enumerate() {
        let id = index + 1;
        let t = plan.spec;
        let sample = Sample::new(t)?;
        let bound = sample.range_bound();
        let orders = plan
            .orders
            .iter()
            .map(|o| o.label())
            .collect::<Vec<_>>()
            .join("|");
        let chunks = plan
            .chunks
            .iter()
            .map(|c| c.to_string())
            .collect::<Vec<_>>()
            .join("|");
        writeln!(
            cases,
            "{id},{},{},{},{},{},{},{},{},{},{},{},{},{},{bound:.17e},{orders},{chunks}",
            plan.suite,
            t.dist.label(),
            t.seed,
            t.n,
            t.p,
            t.scale,
            t.base_q,
            sample.latent_num,
            sample.stored_num,
            sample.changed,
            ids[&stream_key(t)],
            sample.stored.iter().min().unwrap(),
            sample.stored.iter().max().unwrap()
        )?;
        if plans.len() == 1 {
            explicit_inputs(dir, &sample)?;
        }
        for &order in &plan.orders {
            let x = order.apply(&sample.x);
            for e in estimates(&x, &plan.chunks) {
                writeln!(
                    values,
                    "{id},{},{},{},{},{:016x},{:.17e},{},{}",
                    order.label(),
                    e.method,
                    e.chunk,
                    e.tree,
                    e.value.to_bits(),
                    e.value,
                    e.status(sample.stored_num == 0),
                    u8::from(e.value.is_finite() && e.value > bound)
                )?;
                count += 1;
            }
        }
    }
    cases.flush()?;
    values.flush()?;
    crate::report(format_args!(
        "{} cases, {} streams, {count} estimates",
        plans.len(),
        ids.len()
    ))?;
    if extras {
        structural::enumerate(dir)?;
        structural::wider(dir)?;
        threading(dir)?;
    }
    Ok(())
}
/// The main sweep uses a fixed parenthesization in one process. Replay a
/// stratified subset with real workers, comparing both state fields bitwise.
pub fn threading(dir: &Path) -> Result<()> {
    let mut out=csv(&dir.join("threads.csv"),"dist,seed,n,p,scale,base_q,order,chunk,shifted,workers,tree,mean_bits,m2_bits,variance_bits")?;
    let mut count = 0;
    for s in [
        Spec {
            dist: D::Uniform,
            seed: 10001,
            n: 4096,
            p: 48,
            scale: 0,
            base_q: 6,
        },
        Spec {
            dist: D::Triangular,
            seed: 20016,
            n: 4093,
            p: 38,
            scale: -7,
            base_q: -5,
        },
        Spec {
            dist: D::Rare1,
            seed: 0,
            n: 4096,
            p: 42,
            scale: 10,
            base_q: 4,
        },
        Spec {
            dist: D::Rare2,
            seed: 0,
            n: 4097,
            p: 42,
            scale: 10,
            base_q: 4,
        },
    ] {
        let sample = Sample::new(s)?;
        for &order in TWO {
            let x = order.apply(&sample.x);
            for chunk in [1, 64, 257] {
                for shifted in [false, true] {
                    let origin = if shifted { x[0] } else { 0.0 };
                    let reference = k::leaves(&x, chunk, origin);
                    for workers in [2, 3, 4] {
                        let threaded = k::threaded_leaves(&x, chunk, origin, workers);
                        assert_eq!(reference.len(), threaded.len());
                        for (a, b) in reference.iter().zip(&threaded) {
                            check_bits(*a, *b);
                        }
                        for tree in TREES {
                            let expected = k::reduce(&reference, tree);
                            let actual = if tree == Tree::Balanced {
                                k::threaded_balanced(threaded.clone(), workers)
                            } else {
                                k::reduce(&threaded, tree)
                            };
                            check_bits(expected, actual);
                            writeln!(
                                out,
                                "{},{},{},{},{},{},{},{},{},{},{},{:016x},{:016x},{:016x}",
                                s.dist.label(),
                                s.seed,
                                s.n,
                                s.p,
                                s.scale,
                                s.base_q,
                                order.label(),
                                chunk,
                                u8::from(shifted),
                                workers,
                                tree.label(),
                                actual.mean.to_bits(),
                                actual.m2.to_bits(),
                                actual.variance().to_bits()
                            )?;
                            count += 1;
                        }
                    }
                }
            }
        }
    }
    out.flush()?;
    crate::report(format_args!(
        "{count} threaded reductions matched the serial schedule bit for bit"
    ))?;
    Ok(())
}
fn check_bits(a: k::State, b: k::State) {
    assert_eq!(a.n, b.n);
    assert_eq!(a.mean.to_bits(), b.mean.to_bits());
    assert_eq!(a.m2.to_bits(), b.m2.to_bits());
}
