//! Standalone command line reproduction. No network, wall clock, or external crates.
mod metrics;
mod model;
#[cfg(test)]
mod tests;

use metrics::{assess, METHODS};
use model::{build, design, stamp, Spec};
use std::env;
use std::fs::{create_dir, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

type Csv = BufWriter<File>;
fn csv(dir: &Path, name: &str, header: &str) -> io::Result<Csv> {
    let mut file = BufWriter::with_capacity(128 * 1024, File::create(dir.join(name))?);
    writeln!(file, "{header}")?;
    Ok(file)
}

fn edge(id: Option<usize>) -> i32 {
    id.map_or(-1, |i| i as i32)
}

fn write_data(dir: &Path, specs: &[Spec]) -> io::Result<()> {
    // Never overwrite an earlier run. No timestamps or machine paths in CSVs.
    create_dir(dir)?;
    let mut traces = csv(
        dir,
        "traces.csv",
        "trace,split,seed,skew_ms,drift_ppm,calibration_ms,link_ms,burst,step_ms",
    )?;
    let mut clocks = csv(
        dir,
        "clocks.csv",
        "trace,node,offset_us,drift_ppm,in_us,out_us,step_at_us,step_us",
    )?;
    let mut events=csv(dir,"events.csv","trace,id,tx,phase,node,seq,local,msg,true_us,raw_us,offset_hat_us,corrected_us,lamport,hlc_us,hlc_counter,raw_hlc_us,raw_hlc_counter,v0,v1,v2,v3")?;
    let mut metrics=csv(dir,"metrics.csv","trace,method,events,causal,causal_inv,causal_ties,messages,message_inv,message_ties,locals,local_inv,local_ties,concurrent,concurrent_ties,concurrent_distinct_time,concurrent_inv,abs_sum_us,p95_us,max_us")?;
    let (mut rows, mut pairs) = (0usize, 0u64);
    for s in specs {
        let trace = build(s);
        let stamps = stamp(&trace);
        let scores = assess(&trace, &stamps);
        let name = &s.name;
        let f = s.factors;
        writeln!(
            traces,
            "{name},{},{},{},{},{},{},{},{}",
            s.split, f.seed, f.skew, f.drift, f.cal, f.link, f.burst, f.step
        )?;
        for (i, c) in trace.clocks.iter().enumerate() {
            writeln!(
                clocks,
                "{name},{i},{},{},{},{},{},{}",
                c.offset, c.ppm, c.inbound, c.outbound, c.step_at, c.step
            )?;
        }
        for (i, (e, t)) in trace.events.iter().zip(&stamps).enumerate() {
            let [v0, v1, v2, v3] = t.vector;
            writeln!(
                events,
                "{name},{i},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{v0},{v1},{v2},{v3}",
                e.tx,
                e.phase,
                e.node,
                e.seq,
                edge(e.local),
                edge(e.msg),
                e.t,
                t.raw,
                t.raw - t.corrected,
                t.corrected,
                t.lamport,
                t.hlc.0,
                t.hlc.1,
                t.raw_hlc.0,
                t.raw_hlc.1
            )?;
        }
        let n = trace.events.len();
        for (method, m) in METHODS.iter().zip(scores) {
            let (a, b, c, d) = (m.causal, m.messages, m.locals, m.concurrent);
            write!(
                metrics,
                "{name},{},{n},{},{},{},{},{},{},{},{},{},{},{},{},{},",
                method.label(),
                a.total,
                a.inv,
                a.ties,
                b.total,
                b.inv,
                b.ties,
                c.total,
                c.inv,
                c.ties,
                d.total,
                d.ties,
                m.distinct,
                d.inv
            )?;
            match m.error {
                Some(e) => writeln!(metrics, "{},{},{}", e.sum, e.p95, e.max)?,
                None => writeln!(metrics, ",,")?,
            }
        }
        rows += n;
        pairs += scores[0].causal.total + scores[0].concurrent.total;
    }
    for mut f in [traces, clocks, events, metrics] {
        f.flush()?;
    }
    println!("{} traces, {rows} events, {pairs} unordered pairs. Graph/vector checks passed in both directions.",specs.len());
    Ok(())
}
fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().collect();
    let usage="usage: causal-order run {exact|development|holdouts|all} NEW_DIR  or  causal-order replay TRACE_ID NEW_DIR";
    if args.len() != 4 {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, usage));
    }
    let specs: Vec<_> = design()
        .into_iter()
        .filter(|s| match args[1].as_str() {
            "run" => match args[2].as_str() {
                "all" => true,
                "holdouts" => matches!(s.split, "fresh" | "shifted"),
                "exact" | "development" => s.split == args[2],
                _ => false,
            },
            "replay" => s.name == args[2],
            _ => false,
        })
        .collect();
    if specs.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, usage));
    }
    write_data(Path::new(&args[3]), &specs)
}
