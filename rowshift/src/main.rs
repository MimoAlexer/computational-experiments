//! Build with rustc --edition=2021 -C opt-level=3 src/main.rs -o rowshift
mod cache;
mod grid;
mod timing;
mod transpose;
use std::io::{self, Write};
fn main() -> io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let mut out = io::BufWriter::new(io::stdout().lock());
    match args.get(1).map(|s| s.as_str()) {
        Some("trace") => cache::probe(false, &mut out)?,
        Some("case") => cache::probe(true, &mut out)?,
        Some("model") => cache::sweep(&mut out)?,
        Some("check") => {
            let jobs = grid::model_jobs();
            let mut words = 0usize;
            for j in &jobs {
                let mut mem = transpose::Pair::new(j.layout(grid::MAX_PAD));
                let l = j.layout(j.p);
                mem.check(l, j.scan);
                words += l.count();
            }
            writeln!(out,"Verified {} layout/schedule combinations and {} output words, inputs and padding guards.",jobs.len(),words)?;
        }
        Some("bench") if args.len() == 4 => {
            timing::session(
                args[2].parse().expect("session is 1 or 2"),
                std::path::Path::new(&args[3]),
            )?;
        }
        _ => {
            eprintln!("usage: rowshift trace | case | model | check | bench <1|2> <existing-output-directory>");
            std::process::exit(2);
        }
    }
    out.flush()
}
