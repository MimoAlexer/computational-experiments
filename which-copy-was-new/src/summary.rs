//! Per-cell estimates. Every comparison uses the same documents.
use crate::{
    check::{intersection, Changes},
    diff::METHODS,
    source::{widths, File, Trial, N, REPS},
};
use std::io::{self, Write};

#[derive(Debug)]
pub struct Row {
    pub c: Changes,
    pub old_tp: usize,
    pub new_tp: usize,
    pub old_ok: bool,
    pub new_ok: bool,
}
impl Row {
    pub fn new(c: Changes, t: &Trial) -> Self {
        Self {
            old_tp: intersection(&c.old, &t.truth_old),
            new_tp: intersection(&c.new, &t.truth_new),
            old_ok: c.old == t.truth_old,
            new_ok: c.new == t.truth_new,
            c,
        }
    }
    pub fn exact(&self) -> bool {
        self.old_ok && self.new_ok
    }
}

#[derive(Default)]
struct Side {
    exact: usize,
    has_truth: usize,
    f1_sum: f64,
    spurious: usize,
}
impl Side {
    fn push(&mut self, correct: bool, truth_n: usize, pred_n: usize, overlap: usize) {
        self.exact += usize::from(correct);
        if truth_n == 0 {
            self.spurious += usize::from(pred_n > 0);
        } else {
            self.has_truth += 1;
            self.f1_sum += 2.0 * overlap as f64 / (truth_n + pred_n) as f64;
        }
    }
    fn csv(&self, n: usize) -> String {
        let f = if self.has_truth == 0 {
            ".".to_string()
        } else {
            format!("{:.10}", self.f1_sum / self.has_truth as f64)
        };
        let s = if n == self.has_truth {
            ".".to_string()
        } else {
            ratio(self.spurious, n - self.has_truth)
        };
        format!("{},{},{},{}", ratio(self.exact, n), self.has_truth, f, s)
    }
}

#[derive(Default)]
struct Stats {
    exact: usize,
    old: Side,
    new: Side,
    cost: usize,
    hunks: usize,
    long: usize,
    excess: usize,
    expected: Option<f64>,
    strata: [usize; 3],
}
#[derive(Default)]
struct Diff {
    wins: usize,
    losses: usize,
    both: usize,
}
impl Diff {
    fn paired(&mut self, a: bool, b: bool) {
        match (a, b) {
            (true, false) => self.wins += 1,
            (false, true) => self.losses += 1,
            (true, true) => self.both += 1,
            _ => {}
        }
    }
}
#[derive(Default)]
pub struct Cell {
    n: usize,
    strata: [usize; 3],
    invisible: usize,
    unique_opt: usize,
    planted: usize,
    optimum: usize,
    stats: [Stats; 3],
    diffs: [Diff; 3],
    forced_old: usize,
    forced_new: usize,
    true_old: usize,
    true_new: usize,
}
fn ratio(k: usize, n: usize) -> String {
    format!("{:.10}", k as f64 / n as f64)
}
fn opt(x: Option<f64>) -> String {
    x.map(|x| format!("{x:.10}"))
        .unwrap_or_else(|| ".".to_string())
}

/// Conditional means over all possible edit draws for this fixed old file.
fn predict(file: &File, arm: &str, context: bool) -> Option<f64> {
    if file.family == 0 {
        return Some(1.0);
    }
    let w = widths(&file.old);
    let r = w.len() as f64;
    let s = w.iter().filter(|&&x| x == 1).count() as f64;
    let n = N as f64;
    match arm {
        "delete" => Some(r / n),
        "adjacent" => Some(if context {
            (r - s / 2.0) / n
        } else {
            r / (2.0 * n)
        }),
        "edge" => Some(if context { s / (2.0 * n) } else { 0.5 }),
        "flat" => Some(w.iter().map(|&r| r as f64 / (r + 1) as f64).sum::<f64>() / n),
        _ => None,
    }
}
const PAIRS: [(usize, usize); 3] = [(2, 0), (1, 0), (2, 1)];
impl Cell {
    pub fn record(
        &mut self,
        file: &File,
        t: &Trial,
        o: &crate::oracle::Oracle,
        class: usize,
        rows: &[Row; 3],
    ) {
        self.n += 1;
        self.strata[class] += 1;
        self.invisible += usize::from(file.old == t.new);
        self.unique_opt += usize::from(o.unique);
        self.planted += t.truth_old.len() + t.truth_new.len();
        self.optimum += o.cost;
        self.true_old += t.truth_old.len();
        self.true_new += t.truth_new.len();
        self.forced_old += o.forced_old.len();
        self.forced_new += o.forced_new.len();
        for (k, row) in rows.iter().enumerate() {
            let stats = &mut self.stats[k];
            let c = &row.c;
            stats.exact += usize::from(row.exact());
            stats.strata[class] += usize::from(row.exact());
            stats
                .old
                .push(row.old_ok, t.truth_old.len(), c.old.len(), row.old_tp);
            stats
                .new
                .push(row.new_ok, t.truth_new.len(), c.new.len(), row.new_tp);
            stats.cost += c.cost();
            stats.hunks += c.hunks;
            stats.long += usize::from(c.cost() > o.cost);
            stats.excess += c.cost() - o.cost;
            if let Some(p) = predict(file, t.arm, k == 2) {
                *stats.expected.get_or_insert(0.0) += p;
            }
        }
        for (q, &(a, b)) in PAIRS.iter().enumerate() {
            self.diffs[q].paired(rows[a].exact(), rows[b].exact());
        }
    }
    pub fn export(
        &self,
        family: &str,
        arm: &str,
        summary: &mut impl Write,
        pairs: &mut impl Write,
        groups: &mut impl Write,
    ) -> io::Result<()> {
        assert_eq!(self.n, REPS);
        let n = self.n as f64;
        let prefix = format!("{family},{arm}");
        let [u, a, l] = self.strata;
        writeln!(
            groups,
            "{prefix},{},{u},{a},{l},{},{},{},{},{},{},{},{}",
            self.n,
            self.unique_opt,
            self.invisible,
            ratio(self.planted, self.n),
            ratio(self.optimum, self.n),
            self.true_old,
            self.true_new,
            self.forced_old,
            self.forced_new
        )?;
        for (k, stats) in self.stats.iter().enumerate() {
            let [eu, ea, el] = stats.strata;
            writeln!(
                summary,
                "{prefix},{},{},{},{},{},{},{},{},{},{},{},{},{eu},{ea},{el}",
                METHODS[k].0,
                self.n,
                stats.exact,
                ratio(stats.exact, self.n),
                opt(stats.expected.map(|p| p / n)),
                stats.old.csv(self.n),
                stats.new.csv(self.n),
                ratio(stats.cost, self.n),
                ratio(stats.hunks, self.n),
                stats.long,
                ratio(stats.long, self.n),
                ratio(stats.excess, self.n)
            )?;
        }
        for (q, &(i, j)) in PAIRS.iter().enumerate() {
            let d = &self.diffs[q];
            let diff = (d.wins as f64 - d.losses as f64) / n;
            let s2 = ((d.wins + d.losses) as f64 - n * diff * diff) / (n - 1.0);
            let half = 1.96 * (s2.max(0.) / n).sqrt();
            let expected = self.stats[i]
                .expected
                .zip(self.stats[j].expected)
                .map(|(x, y)| (x - y) / n);
            writeln!(
                pairs,
                "{prefix},{},{},{},{},{},{},{},{:.10},{:.10},{:.10},{}",
                METHODS[i].0,
                METHODS[j].0,
                self.n,
                d.wins,
                d.losses,
                d.both,
                self.n - d.wins - d.losses - d.both,
                diff,
                diff - half,
                diff + half,
                opt(expected)
            )?;
        }
        Ok(())
    }
}

pub const SUMMARY:&str="family,arm,method,n,exact_count,exact_rate,conditional_expectation,old_exact,old_nonempty,old_f1,old_spurious,new_exact,new_nonempty,new_f1,new_spurious,mean_cost,mean_hunks,long_count,long_rate,mean_excess,exact_unique,exact_ambiguous,exact_longer_plant";
pub const PAIR_HEADER:&str="family,arm,first,second,n,first_only,second_only,both,neither,delta,low95,high95,conditional_delta";
pub const GROUPS:&str="family,arm,n,shortest_unique,shortest_ambiguous,plant_longer,all_unique_optima,invisible,mean_planted,mean_optimal,true_old_lines,true_new_lines,forced_old_lines,forced_new_lines";
