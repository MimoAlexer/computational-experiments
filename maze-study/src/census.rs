//! Exploratory complete-pair sensitivity analysis on the saved masks.
//! It never regenerates trees, changes the registered data, or makes decisions.
use crate::grid::{Grid, Tree};
use crate::sample::METHODS;
use crate::stats::{Stats, CONTRASTS};
use crate::study::{BLOCKS, GRIDS, PANELS};
use crate::writer;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

fn parse_mask(g: &Grid, hex: &str) -> Tree {
    let mut tree = Tree::new(g.n);
    let digits = hex.strip_prefix("0x").unwrap();
    assert_eq!(digits.len(), g.edges.len().div_ceil(4));
    for (k, chr) in digits.chars().rev().enumerate() {
        let nibble = chr.to_digit(16).unwrap();
        for bit in 0..4 {
            if (nibble >> bit) & 1 != 0 {
                let (a, b) = g.edges[k * 4 + bit];
                tree.add(a, b);
            }
        }
    }
    tree
}

/// Return the sum of path lengths in each Manhattan-distance bucket.
/// In a preorder list, the shallowest vertex in (i,j] is one level
/// below the lowest common ancestor of vertices i and j. As j advances
/// we need just one running minimum. Distances are exact integers.
pub fn buckets(g: &Grid, t: &Tree) -> Vec<u64> {
    assert!(g.n <= 4096);
    let mut todo = vec![(0, g.n, 0_u32)];
    let mut nodes = Vec::with_capacity(g.n);
    while let Some((u, parent, depth)) = todo.pop() {
        nodes.push(((u % g.w) as u32, (u / g.w) as u32, depth));
        for &v in t.around(u) {
            if v != parent {
                todo.push((v, u, depth + 1));
            }
        }
    }
    assert_eq!(nodes.len(), g.n);
    let mut totals = vec![0_u64; g.w + g.h - 1];
    for (i, &(x, y, d)) in nodes.iter().enumerate() {
        let mut lowest = u32::MAX;
        for &(xx, yy, dd) in &nodes[i + 1..] {
            lowest = lowest.min(dd);
            let dist = d + dd + 2 - 2 * lowest;
            totals[(x.abs_diff(xx) + y.abs_diff(yy)) as usize] += u64::from(dist);
        }
    }
    totals
}

fn get_lines(dir: &Path, name: &str) -> io::Result<impl Iterator<Item = io::Result<String>>> {
    Ok(BufReader::new(File::open(dir.join(name))?).lines().skip(1))
}
fn stats(x: &[f64]) -> String {
    let s = Stats::new(x);
    let (lo, hi) = s.bounds(1.96);
    format!("{:.12},{lo:.12},{hi:.12}", s.mean)
}
pub fn write(dir: &Path) -> io::Result<()> {
    let mut raw = get_lines(dir, "mazes.csv")?;
    let mut trees = get_lines(dir, "trees.csv")?;
    let mut table = writer(dir, "pair_census.csv")?;
    let mut summary = writer(dir, "census_summary.csv")?;
    let mut contrasts = writer(dir, "census_contrasts.csv")?;
    let mut exceptions = writer(dir, "route_reversals.csv")?;
    writeln!(
        table,
        "w,h,panel,block,method,pairs,census_tortuosity,wall_detour,distance_sums_by_manhattan"
    )?;
    writeln!(summary,"w,h,method,n,census_mean,census_lo95,census_hi95,sample_minus_census,error_lo95,error_hi95,error_rms,wall_mean,wall_lo95,wall_hi95")?;
    writeln!(contrasts,"w,h,left,right,n,census_difference,lo95,hi95,below,ties,above,wall_difference,wall_lo95,wall_hi95")?;
    writeln!(
        exceptions,
        "w,h,panel,block,comparator,sampled_difference,census_difference"
    )?;
    let mut pair_count = 0u64;
    for (w, h) in GRIDS {
        let g = Grid::new(w, h);
        let pairs = g.n * (g.n - 1) / 2;
        let walls = g.edges.len() - (g.n - 1);
        let mut records = Vec::with_capacity(2 * BLOCKS);
        for panel in PANELS {
            for block in 0..BLOCKS {
                let mut values = [[0f64; 3]; 5];
                for (j, m) in METHODS.into_iter().enumerate() {
                    let text = raw.next().unwrap()?;
                    let line = trees.next().unwrap()?;
                    let header = format!("{w},{h},{panel},{block},{},", m.name());
                    let obs = text
                        .strip_prefix(&header)
                        .unwrap()
                        .split(',')
                        .collect::<Vec<_>>();
                    let tree = parse_mask(&g, line.strip_prefix(&header).unwrap());
                    let walk = tree.checked(&g);
                    let totals = buckets(&g, &tree);
                    let sum = totals.iter().sum::<u64>();
                    assert_eq!(sum, obs[8].parse::<u64>().unwrap());
                    assert_eq!(sum, walk.sum_distances());
                    assert_eq!(totals[0], 0);
                    let census = totals
                        .iter()
                        .enumerate()
                        .skip(1)
                        .map(|(d, &s)| s as f64 / d as f64)
                        .sum::<f64>()
                        / pairs as f64;
                    let wall = (totals[1] - (g.n - 1) as u64) as f64 / walls as f64;
                    assert!(census >= 1. && wall >= 3.);
                    let sampled = obs[14].parse::<f64>().unwrap();
                    values[j] = [census, sampled, wall];
                    let encoded = totals[1..]
                        .iter()
                        .map(u64::to_string)
                        .collect::<Vec<_>>()
                        .join("|");
                    writeln!(table, "{header}{pairs},{census:.15},{wall:.15},{encoded}")?;
                    pair_count += pairs as u64;
                }
                for j in [2, 3] {
                    let ds = values[0][1] - values[j][1];
                    let dc = values[0][0] - values[j][0];
                    if ds < 0. || dc < 0. {
                        writeln!(
                            exceptions,
                            "{w},{h},{panel},{block},{},{ds:.12},{dc:.12}",
                            METHODS[j].name()
                        )?;
                    }
                }
                records.push(values);
            }
            println!("Census {w}x{h} panel {panel} complete, {pair_count} pairs so far");
        }
        for (j, m) in METHODS.into_iter().enumerate() {
            let all = records.iter().map(|r| r[j][0]).collect::<Vec<_>>();
            let err = records
                .iter()
                .map(|r| r[j][1] - r[j][0])
                .collect::<Vec<_>>();
            let wall = records.iter().map(|r| r[j][2]).collect::<Vec<_>>();
            let rms = (err.iter().map(|v| v * v).sum::<f64>() / err.len() as f64).sqrt();
            writeln!(
                summary,
                "{w},{h},{},{},{},{},{rms:.12},{}",
                m.name(),
                all.len(),
                stats(&all),
                stats(&err),
                stats(&wall)
            )?;
        }
        for (a, b) in CONTRASTS {
            let delta = |k: usize| {
                records
                    .iter()
                    .map(|r| r[a][k] - r[b][k])
                    .collect::<Vec<_>>()
            };
            let d = delta(0);
            let below = d.iter().filter(|&&v| v < 0.).count();
            let above = d.iter().filter(|&&v| v > 0.).count();
            writeln!(
                contrasts,
                "{w},{h},{},{},{},{},{below},{},{above},{}",
                METHODS[a].name(),
                METHODS[b].name(),
                d.len(),
                stats(&d),
                d.len() - below - above,
                stats(&delta(2))
            )?;
        }
    }
    assert!(raw.next().is_none() && trees.next().is_none());
    for w in [&mut table, &mut summary, &mut contrasts, &mut exceptions] {
        w.flush()?;
    }
    println!("PASS: {pair_count} path lengths enumerated, all cut sums matched");
    Ok(())
}
