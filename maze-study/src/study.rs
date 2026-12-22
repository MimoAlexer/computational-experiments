//! Paired-block simulation, packed edge masks, route-level data and summaries.
use crate::grid::Grid;
use crate::measure::{measure, Pairs, METRICS, PAIRS};
use crate::rng::{seed, Rng};
use crate::sample::METHODS;
use crate::stats::{summarize, Block};
use crate::writer;
use std::io::{self, Write};
use std::path::Path;

pub const GRIDS: [(usize, usize); 4] = [(16, 16), (32, 32), (64, 64), (64, 16)];
pub const BLOCKS: usize = 1024;
pub const PANELS: [&str; 2] = ["A", "B"];

pub fn write(dir: &Path) -> io::Result<()> {
    let mut raw = writer(dir, "mazes.csv")?;
    let mut trees = writer(dir, "trees.csv")?;
    let mut routes = writer(dir, "routes.csv")?;
    let mut means = writer(dir, "summary.csv")?;
    let mut diffs = writer(dir, "contrasts.csv")?;
    let mut primary = writer(dir, "primary.csv")?;
    let mut first = writer(dir, "first_reversal.csv")?;
    let mut found = false;
    writeln!(raw,"w,h,panel,block,method,random_root,generation_root,root_seed,pair_seed,maze_seed,leaves,perimeter_leaves,interior_leaves,sum_distances,turns,turn_slots,{}",METRICS.join(","))?;
    writeln!(trees, "w,h,panel,block,method,mask_hex")?;
    write!(routes, "w,h,panel,block,pair,a,b,manhattan")?;
    for m in METHODS {
        write!(routes, ",{}_length,{}_turns", m.name(), m.name())?;
    }
    writeln!(routes)?;
    writeln!(
        means,
        "w,h,panel,method,metric,n,mean,sd,se,lo95,hi95,p05,p50,p95"
    )?;
    writeln!(
        diffs,
        "w,h,panel,left,right,metric,n,mean,sd,se,lo95,hi95,below,ties,above"
    )?;
    writeln!(
        primary,
        "w,h,panel,metric,positive,negative,n,effect,se,lo,hi,reversals,ties,decision"
    )?;
    writeln!(first, "w,h,panel,block,dfs_nw_se,wilson_nw_se")?;
    for (gi, (w, h)) in GRIDS.into_iter().enumerate() {
        let g = Grid::new(w, h);
        let mut data: Vec<Block> = Vec::with_capacity(PANELS.len() * BLOCKS);
        for (pi, panel) in PANELS.into_iter().enumerate() {
            for i in 0..BLOCKS {
                let key = |tag| seed(2, gi, pi, i, tag);
                let root = Rng::new(key(1)).below(g.n);
                let mut pair_rng = Rng::new(key(2));
                let pairs: Pairs = std::array::from_fn(|_| pair_rng.pair(g.n));
                let prefix = format!("{w},{h},{panel},{i}");
                let mut record = Block::default();
                let mut paths = [[(0usize, 0usize); PAIRS]; 5];
                for (j, m) in METHODS.into_iter().enumerate() {
                    let maze_key = key(m.tag());
                    let tree = m.generate(&g, root, maze_key);
                    let obs = measure(&g, &tree, &pairs);
                    let start = m.root(root).map(|v| v.to_string()).unwrap_or_default();
                    write!(raw,"{prefix},{},{root},{start},0x{:016x},0x{:016x},0x{maze_key:016x},{},{},{},{},{},{}",m.name(),key(1),key(2),obs.leaves,obs.outer,obs.inner,obs.sum_dist,obs.turns,obs.slots)?;
                    for v in obs.x {
                        write!(raw, ",{v:.15}")?;
                    }
                    writeln!(raw)?;
                    writeln!(trees, "{prefix},{},0x{}", m.name(), tree.hex(&g))?;
                    record[j] = obs.x;
                    paths[j] = obs.paths;
                }
                for (p, &(a, b)) in pairs.iter().enumerate() {
                    write!(routes, "{prefix},{p},{a},{b},{}", g.distance(a, b))?;
                    for row in &paths {
                        write!(routes, ",{},{}", row[p].0, row[p].1)?;
                    }
                    writeln!(routes)?;
                }
                if !found && record[0][8] < record[3][8] {
                    writeln!(first, "{prefix},{},{}", record[0][8], record[3][8])?;
                    found = true;
                }
                data.push(record);
            }
            summarize(
                &format!("{w},{h},{panel}"),
                &data[pi * BLOCKS..],
                true,
                &mut means,
                &mut diffs,
                &mut primary,
            )?;
            println!(
                "{w}x{h} panel {panel}: {} validated trees, {} measured routes",
                BLOCKS * 5,
                BLOCKS * 5 * PAIRS
            );
        }
        summarize(
            &format!("{w},{h},AB"),
            &data,
            false,
            &mut means,
            &mut diffs,
            &mut primary,
        )?;
    }
    for f in [
        &mut raw,
        &mut trees,
        &mut routes,
        &mut means,
        &mut diffs,
        &mut primary,
        &mut first,
    ] {
        f.flush()?;
    }
    Ok(())
}
