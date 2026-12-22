# Maze generators

Spanning-tree generator effects on path lengths.

Run these source-only commands in this folder using Rust 1.85.1 (or compatible) and/or Python 3.10+ and C++17 as applicable. Output directories must not already exist. Long sweeps can need substantial CPU time and disk. This trimmed edition omits reference CSVs, figures, reports, original archive manifests and publication scripts, so it regenerates primary raw calculations rather than reproducing the archival byte-comparison package. Original frozen research protocol included where cleared.

```sh
rustc --edition 2021 -C opt-level=3 -C overflow-checks=yes --test src/main.rs -o maze-tests
./maze-tests
rustc --edition 2021 -C opt-level=3 -C overflow-checks=yes src/main.rs -o maze
./maze exact raw
python3 -B audit_exact.py raw/exact.csv
./maze audit raw
./maze large raw
python3 -B check_tables.py raw
```

These are controlled synthetic experiments, not production measurements. Original study testing was conducted during the December 19 research batch with AI assistance. No claim of independent discovery or peer review is made.
