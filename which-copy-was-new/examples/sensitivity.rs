//! Exploratory two-factor tie diagnostic, written after the registered run.
//! An independent scalar objective and explicit boundary tokens reproduce the
//! registered lexicographic optimizer when the bonus and MDI are selected.
use same_line::{
    check::checked,
    diff::{self, Op, Patch},
    oracle::inspect,
    source::{File, FAMILIES, REPS},
};
use std::{
    collections::BTreeMap,
    env, fs,
    io::{self, BufWriter, Write},
    path::PathBuf,
};

fn pad(s: &[u16]) -> Vec<i32> {
    std::iter::once(-1)
        .chain(s.iter().map(|&x| i32::from(x)))
        .chain(std::iter::once(-2))
        .collect()
}
fn solve(a: &[u16], b: &[u16], bonus: bool, delete_first: bool) -> Patch {
    let (n, m) = (a.len(), b.len());
    let (x, y) = (pad(a), pad(b));
    let weight = 1 + 2 * n.min(m);
    let mut scores = vec![vec![0usize; m + 1]; n + 1];
    let mut moves = vec![vec![b' '; m + 1]; n + 1];
    for i in (0..=n).rev() {
        for j in (0..=m).rev() {
            if i == n && j == m {
                continue;
            }
            let mut choice = (0, 0, b' ');
            if i < n {
                choice = choice.max((scores[i + 1][j], if delete_first { 2 } else { 1 }, b'D'));
            }
            if j < m {
                choice = choice.max((scores[i][j + 1], if delete_first { 1 } else { 2 }, b'I'));
            }
            if i < n && j < m && a[i] == b[j] {
                let extra = if bonus {
                    usize::from(x[i] == y[j]) + usize::from(x[i + 2] == y[j + 2])
                } else {
                    0
                };
                choice = choice.max((weight + scores[i + 1][j + 1] + extra, 3, b'M'));
            }
            (scores[i][j], moves[i][j]) = (choice.0, choice.2);
        }
    }
    let mut p = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < n || j < m {
        match moves[i][j] {
            b'M' => {
                p.push(Op::Keep);
                i += 1;
                j += 1;
            }
            b'D' => {
                p.push(Op::Drop);
                i += 1;
            }
            b'I' => {
                p.push(Op::Add(b[j]));
                j += 1;
            }
            _ => unreachable!(),
        }
    }
    p
}
fn indices(v: &[usize]) -> String {
    if v.is_empty() {
        ".".into()
    } else {
        v.iter().map(usize::to_string).collect::<Vec<_>>().join(" ")
    }
}
fn main() -> io::Result<()> {
    let root = PathBuf::from(env::args().nth(1).expect("output directory")).join("exploratory");
    fs::create_dir_all(root.parent().unwrap())?;
    fs::create_dir(&root)?;
    let mut tapes = BufWriter::new(fs::File::create(root.join("patches.csv"))?);
    let mut table = BufWriter::new(fs::File::create(root.join("summary.csv"))?);
    writeln!(
        tapes,
        "family,rep,arm,bonus,tie,tape,old,new,cost,hunks,exact"
    )?;
    writeln!(
        table,
        "family,arm,bonus,tie,n,exact_count,exact_rate,mean_hunks"
    )?;
    let mut total = 0;
    for (f, &family) in FAMILIES.iter().enumerate() {
        let mut cells = BTreeMap::new();
        for rep in 0..REPS {
            let file = File::draw(f, rep);
            for trial in file.histories() {
                let (a, b) = (&file.old, &trial.new);
                let oracle = inspect(a, b);
                let reference = diff::context(a, b);
                checked(a, b, &reference);
                for bonus in [false, true] {
                    let mut last = None;
                    for delete_first in [true, false] {
                        let tie = if delete_first { "MDI" } else { "MID" };
                        let patch = solve(a, b, bonus, delete_first);
                        let c = checked(a, b, &patch);
                        assert_eq!(c.cost(), oracle.cost);
                        if bonus && delete_first {
                            assert_eq!(patch, reference);
                        }
                        if trial.source.is_some() && !delete_first {
                            assert_eq!(last.as_ref(), Some(&patch));
                        }
                        let exact =
                            usize::from(c.old == trial.truth_old && c.new == trial.truth_new);
                        let tape: String = patch
                            .iter()
                            .map(|x| match x {
                                Op::Keep => 'M',
                                Op::Drop => 'D',
                                Op::Add(_) => 'I',
                            })
                            .collect();
                        let on = u8::from(bonus);
                        writeln!(
                            tapes,
                            "{family},{rep},{},{on},{tie},{tape},{},{},{},{},{exact}",
                            trial.arm,
                            indices(&c.old),
                            indices(&c.new),
                            c.cost(),
                            c.hunks
                        )?;
                        let cell = cells
                            .entry((trial.arm, on, tie))
                            .or_insert((0usize, 0usize, 0usize));
                        cell.0 += 1;
                        cell.1 += exact;
                        cell.2 += c.hunks;
                        last = Some(patch);
                        total += 1;
                    }
                }
            }
        }
        for ((arm, on, tie), (n, count, hunks)) in cells {
            assert_eq!(n, REPS);
            writeln!(
                table,
                "{family},{arm},{on},{tie},{n},{count},{:.10},{:.10}",
                count as f64 / n as f64,
                hunks as f64 / n as f64
            )?;
        }
    }
    assert_eq!(total, 4 * 53248);
    println!("{total} exploratory patches checked, including 53248 exact reproductions of original Context");
    tapes.flush()?;
    table.flush()
}
