use std::path::Path;
use std::str::FromStr;
use variance_at_one_tick::data::{Distribution, Order, Spec, ALL_ORDERS};
use variance_at_one_tick::{structural, study, timing, Result};

const HELP: &str = "variance-at-one-tick | population variance in binary64

  witness [N]         Show the one-step translation example (default 4096)
  study NEW_DIR       Run the deterministic sweeps, identities and worker checks
  bench NEW_CSV       Record single-threaded batches (use --release)
  case NEW_DIR [options]
      --dist uniform|triangular|alternating|rare1|rare2
      --n 4096 --seed 10001 --p 38 --scale 0 --base-q 6
      --orders given,ascending,descending,extremes --chunks 1,16,64,257

B = (base-q / 4) * 2^(p + scale), tick = 2^(scale - 10).
Pass --base-q 0 for zero offset. Allowed n 1..65536, p 0..58,
scale -12..12 and base-q -7..7. No existing output is overwritten.";

fn parse_case(args: &[String]) -> Result<study::Plan> {
    if args.len() % 2 != 0 {
        return Err("each case option requires a value".into());
    }
    let mut spec = Spec {
        dist: Distribution::Uniform,
        seed: 10001,
        n: 4096,
        p: 38,
        scale: 0,
        base_q: 6,
    };
    let mut orders = ALL_ORDERS.to_vec();
    let mut chunks = vec![1, 16, 64, 257];
    let mut seen = std::collections::BTreeSet::new();
    for pair in args.chunks_exact(2) {
        let value = &pair[1];
        if !seen.insert(&pair[0]) {
            return Err(format!("duplicate option {}", pair[0]).into());
        }
        match pair[0].as_str() {
            "--n" => spec.n = value.parse()?,
            "--seed" => spec.seed = value.parse()?,
            "--dist" => spec.dist = value.parse()?,
            "--scale" => spec.scale = value.parse()?,
            "--base-q" => spec.base_q = value.parse()?,
            "--p" => spec.p = value.parse()?,
            "--orders" => {
                orders = value
                    .split(',')
                    .map(Order::from_str)
                    .collect::<std::result::Result<_, _>>()?
            }
            "--chunks" => {
                chunks = value
                    .split(',')
                    .map(str::parse)
                    .collect::<std::result::Result<_, _>>()?
            }
            _ => return Err(format!("unknown option {}", pair[0]).into()),
        }
    }
    Ok(study::Plan::new("custom", spec, &orders, &chunks))
}

fn run() -> Result<()> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    match args.first().map(String::as_str) {
        None | Some("witness") if args.len() <= 2 => {
            let n = if let Some(s) = args.get(1) {
                s.parse()?
            } else {
                4096
            };
            structural::witness(n)
        }
        Some("-h" | "--help" | "help") => {
            variance_at_one_tick::report(format_args!("{HELP}"))?;
            Ok(())
        }
        Some("study") if args.len() == 2 => study::run(Path::new(&args[1]), &study::grid(), true),
        Some("case") if args.len() >= 2 => {
            study::run(Path::new(&args[1]), &[parse_case(&args[2..])?], false)
        }
        Some("bench") if args.len() == 2 => timing::bench(Path::new(&args[1])),
        _ => Err(format!("invalid command or arguments\n\n{HELP}").into()),
    }
}
fn main() {
    if let Err(e) = run() {
        eprintln!("variance-at-one-tick: {e}");
        std::process::exit(2);
    }
}
