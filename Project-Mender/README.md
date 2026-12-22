# Mender

Synthetic damage and local repair allocation in civilian outdoor enclosure coatings.

Run these source-only commands in this folder using Rust 1.85.1 (or compatible) and/or Python 3.10+ and C++17 as applicable. Output directories must not already exist. Long sweeps can need substantial CPU time and disk. This trimmed edition omits reference CSVs, figures, reports, original archive manifests and publication scripts, so it regenerates primary raw calculations rather than reproducing the archival byte-comparison package. Original frozen research protocol included where cleared.

```sh
python3 -m mender --help
python3 -m mender run
python3 -m mender run --config configs/main.json --out runs/custom/main
python3 -m mender.analyze --root runs/custom --only main
```

These are controlled synthetic experiments, not production measurements. Original study testing was conducted during the December 19 research batch with AI assistance. No claim of independent discovery or peer review is made.
