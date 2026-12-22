# Gradient Lab

Requantization and dithering comparisons.

Run these source-only commands in this folder using Rust 1.85.1 (or compatible) and/or Python 3.10+ and C++17 as applicable. Output directories must not already exist. Long sweeps can need substantial CPU time and disk. This trimmed edition omits reference CSVs, figures, reports, original archive manifests and publication scripts, so it regenerates primary raw calculations rather than reproducing the archival byte-comparison package. Original frozen research protocol included where cleared.

```sh
cargo test --release --locked --offline
cargo build --release --locked --offline
target/release/gradient-lab controls scratch-out
target/release/gradient-lab main scratch-out/main
target/release/gradient-lab sensitivity scratch-out/sensitivity
target/release/gradient-lab holdout scratch-out/holdout
```

These are controlled synthetic experiments, not production measurements. Original study testing was conducted during the December 19 research batch with AI assistance. No claim of independent discovery or peer review is made.
