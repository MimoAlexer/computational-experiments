//! Command-line driver. Build, run and inspect results without external crates.
use same_line::{
    check::checked,
    diff::{tape, Op, METHODS},
    oracle::inspect,
    source::{encode, run, widths, File, Trial, FAMILIES, REPS, ROOT},
    summary::{Cell, Row, GROUPS, PAIR_HEADER, SUMMARY},
};
use std::{
    collections::BTreeMap,
    env, fs,
    io::{self, BufWriter, Write},
    path::Path,
};

fn indices(v: &[usize]) -> String {
    if v.is_empty() {
        ".".to_string()
    } else {
        v.iter().map(usize::to_string).collect::<Vec<_>>().join(" ")
    }
}
fn csv(path: &Path, name: &str, header: &str) -> io::Result<BufWriter<fs::File>> {
    let mut f = BufWriter::new(
        fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path.join(name))?,
    );
    writeln!(f, "{header}")?;
    Ok(f)
}
fn export_tape(patch: &[Op]) -> String {
    patch
        .iter()
        .map(|op| match op {
            Op::Keep => 'M',
            Op::Drop => 'D',
            Op::Add(_) => 'I',
        })
        .collect()
}
fn class(t: &Trial, cost: usize, unique: bool) -> usize {
    let planted = t.truth_old.len() + t.truth_new.len();
    assert!(cost <= planted);
    if cost < planted {
        2
    } else if unique {
        0
    } else {
        1
    }
}
fn valid_labels(t: &Trial, f: &File) {
    let (minus, plus) = (&t.truth_old, &t.truth_new);
    let (d, i) = match t.arm {
        "delete" => (1, 0),
        "insert" | "adjacent" | "flat" | "edge" => (0, 1),
        "two" | "two_fresh" | "swap" => (2, 2),
        "fresh" | "retype" => (1, 1),
        _ => unreachable!(),
    };
    assert_eq!((minus.len(), plus.len()), (d, i));
    if matches!(t.arm, "two" | "two_fresh") {
        assert!(minus[1] - minus[0] >= 2);
        assert_eq!(minus, plus);
    }
    if t.arm == "retype" {
        assert!(minus[0].abs_diff(plus[0]) >= 2);
    }
    if let Some(src) = t.source {
        let (l, h) = run(&f.old, src);
        let at = plus[0];
        assert!(l <= at && at <= h && t.new[at] == f.old[src]);
        if t.arm == "edge" {
            assert!(at == l || at == h);
        }
        if t.arm == "adjacent" {
            assert!(at == src || at == src + 1);
        }
    }
}
fn execute(root: &Path, phase: &str, families: std::ops::Range<usize>) -> io::Result<()> {
    let path = root.join(phase);
    fs::create_dir_all(root)?;
    // Never truncate an existing run. Choose an unused output directory.
    fs::create_dir(&path)?;
    let mut docs = csv(
        &path,
        "documents.csv",
        "family,rep,seed_hex,old,runs,singletons,widths",
    )?;
    let mut trials=csv(&path,"histories.csv","family,rep,arm,source,new,truth_old,truth_new,planted,optimal,possible_edges,unique,forced_old,forced_new,class")?;
    let mut patches = csv(
        &path,
        "patches.csv",
        "family,rep,arm,method,tape,old,new,cost,hunks,old_tp,new_tp,old_exact,new_exact,exact",
    )?;
    let mut summary = csv(&path, "summary.csv", SUMMARY)?;
    let mut pairs = csv(&path, "paired.csv", PAIR_HEADER)?;
    let mut groups = csv(&path, "strata.csv", GROUPS)?;
    let mut total = 0;
    println!("phase={phase} root=0x{ROOT:016x}");
    for family in families {
        let name = FAMILIES[family];
        let mut cells: BTreeMap<&str, Cell> = BTreeMap::new();
        for rep in 0..REPS {
            let f = File::draw(family, rep);
            let w = widths(&f.old);
            let singles = w.iter().filter(|&&x| x == 1).count();
            writeln!(
                docs,
                "{name},{rep},{:016x},{},{},{},{}",
                f.seed,
                encode(&f.old),
                w.len(),
                singles,
                indices(&w)
            )?;
            let mut copy_patches = None;
            let ts = f.histories();
            assert_eq!(ts.len(), if family == 0 { 4 } else { 8 });
            for t in ts {
                valid_labels(&t, &f);
                let o = inspect(&f.old, &t.new);
                let group = class(&t, o.cost, o.unique);
                if family == 0 {
                    assert_eq!(group, 0);
                }
                if t.arm == "swap" {
                    assert_eq!(o.cost, 2);
                    assert_eq!(group, 2);
                }
                let key = format!("{name},{rep},{}", t.arm);
                let src = t
                    .source
                    .map(|x| x.to_string())
                    .unwrap_or_else(|| ".".to_string());
                let plant = t.truth_old.len() + t.truth_new.len();
                writeln!(
                    trials,
                    "{key},{src},{},{},{},{plant},{},{},{},{},{},{}",
                    encode(&t.new),
                    indices(&t.truth_old),
                    indices(&t.truth_new),
                    o.cost,
                    o.edges,
                    u8::from(o.unique),
                    indices(&o.forced_old),
                    indices(&o.forced_new),
                    ["unique", "ambiguous", "longer"][group]
                )?;
                let predictions = METHODS.map(|(_, solve)| solve(&f.old, &t.new));
                if t.arm == "adjacent" {
                    copy_patches = Some(predictions.clone());
                }
                if matches!(t.arm, "flat" | "edge") {
                    assert_eq!(copy_patches.as_ref(), Some(&predictions));
                }
                let mut rows = Vec::new();
                for (k, patch) in predictions.iter().enumerate() {
                    let method = METHODS[k].0;
                    let changes = checked(&f.old, &t.new, patch);
                    let cost = changes.cost();
                    assert!(cost >= o.cost);
                    if method != "patience" {
                        assert_eq!(cost, o.cost, "{key},{method}");
                    }
                    if cost == o.cost {
                        assert!(o.forced_old.iter().all(|i| changes.old.contains(i)));
                        assert!(o.forced_new.iter().all(|j| changes.new.contains(j)));
                        if o.unique {
                            assert_eq!(o.forced_old, changes.old);
                            assert_eq!(o.forced_new, changes.new);
                        }
                    }
                    if let Some(src) = t.source {
                        let (lo, hi) = run(&f.old, src);
                        assert_eq!(cost, 1);
                        let at = changes.new[0];
                        if k == 2 && hi - lo > 1 {
                            assert!(lo < at && at < hi);
                        } else {
                            assert_eq!(at, hi);
                        }
                    }
                    let row = Row::new(changes, &t);
                    if group == 0 && cost == o.cost {
                        assert!(row.exact());
                    }
                    if group == 2 && cost == o.cost {
                        assert!(!row.exact());
                    }
                    if family == 0 {
                        assert!(row.exact());
                    }
                    writeln!(
                        patches,
                        "{key},{method},{},{},{},{cost},{},{},{},{},{},{}",
                        export_tape(patch),
                        indices(&row.c.old),
                        indices(&row.c.new),
                        row.c.hunks,
                        row.old_tp,
                        row.new_tp,
                        u8::from(row.old_ok),
                        u8::from(row.new_ok),
                        u8::from(row.exact())
                    )?;
                    rows.push(row);
                }
                let rows: [Row; 3] = rows.try_into().unwrap();
                cells
                    .entry(t.arm)
                    .or_default()
                    .record(&f, &t, &o, group, &rows);
                total += 1;
            }
        }
        assert_eq!(cells.len(), if family == 0 { 4 } else { 8 });
        for (arm, cell) in cells {
            cell.export(name, arm, &mut summary, &mut pairs, &mut groups)?;
        }
        println!("  {name} {REPS} files complete");
    }
    for writer in [
        &mut docs,
        &mut trials,
        &mut patches,
        &mut summary,
        &mut pairs,
        &mut groups,
    ] {
        writer.flush()?;
    }
    assert_eq!(
        total,
        if phase == "main" {
            36 * REPS
        } else {
            16 * REPS
        }
    );
    println!(
        "{total} histories, {} patches replayed and checked",
        3 * total
    );
    Ok(())
}

fn show(family: &str, rep: usize, arm: &str) {
    let i = FAMILIES
        .iter()
        .position(|&q| q == family)
        .expect("unknown family");
    let f = File::draw(i, rep);
    let t = f
        .histories()
        .into_iter()
        .find(|t| t.arm == arm)
        .expect("unknown arm for this family");
    let o = inspect(&f.old, &t.new);
    println!("{family} / {rep} / {arm}, one symbol per line, zero-based positions");
    println!("old  {}\nnew  {}", encode(&f.old), encode(&t.new));
    println!(
        "plant  -{:?} +{:?}, optimum {}, unique {}, forced -{:?} +{:?}",
        t.truth_old, t.truth_new, o.cost, o.unique, o.forced_old, o.forced_new
    );
    for (method, solve) in METHODS {
        let p = solve(&f.old, &t.new);
        let c = checked(&f.old, &t.new, &p);
        println!(
            "{method:8} {}  -{:?} +{:?}, cost {}, hunks {}",
            tape(&p),
            c.old,
            c.new,
            c.cost(),
            c.hunks
        );
    }
}
fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    match args.as_slice() {
        [cmd, family, rep, arm] if cmd == "show" => {
            show(family, rep.parse().expect("rep must be 0 to 1023"), arm)
        }
        [phase, out] if matches!(phase.as_str(), "main" | "holdout" | "all") => {
            if phase != "holdout" {
                execute(Path::new(out), "main", 0..5)?;
            }
            if phase != "main" {
                execute(Path::new(out), "holdout", 5..7)?;
            }
        }
        _ => {
            eprintln!("Usage: same-line <main|holdout|all> <new-results-directory>\n       same-line show <family> <rep 0..1023> <arm>");
            std::process::exit(2);
        }
    }
    Ok(())
}
