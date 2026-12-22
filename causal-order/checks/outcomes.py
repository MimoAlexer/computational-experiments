#!/usr/bin/env python3
"""Re-evaluate the registered predictions from summary counts and the raw metrics."""
import csv
import sys
from pathlib import Path


def rows(folder, name):
    with (folder / (name + ".csv")).open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def test(ok, label):
    print("PASS" if ok else "FAIL", label)
    if not ok:
        raise ValueError(label)


def main(root):
    tab = root / "tables"
    agg = {(r["split"], r["method"]): r for r in rows(tab, "split")}
    controls = {(r["split"], r["condition"], r["method"]): r for r in rows(tab, "controls")}
    marginal = {(r["split"], r["factor"], r["level"], r["method"]): r
                for r in rows(tab, "marginals")}
    paired = {r["split"]: r for r in rows(tab, "paired") if r["step_ms"] == "all"}
    shifts = {r["trace"]: int(r["step_ms"]) for r in rows(root / "data", "traces")
              if r["split"] != "exact"}
    violations = 0
    for r in rows(root / "data", "metrics"):
        if r["trace"] in shifts and r["method"] in ("raw", "corrected"):
            violations += int(int(r["local_inv"]) != int(shifts[r["trace"]] < 0))
    for s in ("development", "fresh"):
        fixed = controls[s, "fixed_offsets_only", "corrected"]
        asymmetric = controls[s, "perfect_wall_bad_calibration", "corrected"]
        raw = controls[s, "perfect_wall_bad_calibration", "raw"]
        test(int(fixed["abs_sum_us"]) == int(fixed["causal_inv"]) == 0
             and int(asymmetric["message_inv"]) > int(asymmetric["message_ties"])
             and int(raw["message_inv"]) == int(raw["abs_sum_us"]) == 0,
             f"H1 {s} fixed offset and biased calibration controls")
        drift = controls[s, "drift_only_500_L8", "corrected"]
        test(int(drift["message_inv"]) > 0, f"H2 {s} drift with short legs")
        test(float(marginal[s, "burst", "8", "hlc"]["concurrent_share_pct"]) >
             float(marginal[s, "burst", "1", "hlc"]["concurrent_share_pct"]),
             f"H4 {s} concurrency rises with burst size")
    test(violations == 0, "H2 every negative step causes exactly one local reversal, no others")
    for s in ("development", "fresh", "shifted"):
        test(all(int(agg[s, m][k]) == 0 for m in ("lamport", "hlc", "raw_hlc")
                 for k in ("causal_inv", "causal_ties")),
             f"H3 {s} logical invariants (vectors checked in simulator)")
    for s in ("fresh", "shifted"):
        test(0 < int(agg[s, "hlc"]["concurrent_inv"]) < int(agg[s, "lamport"]["concurrent_inv"])
             and agg[s, "hlc"]["concurrent_distinct_time"] == agg[s, "lamport"]["concurrent_distinct_time"],
             f"H4 {s} concurrent chronological disagreements are nonzero, lower with HLC")
        test(int(paired[s]["hlc_mae_worse"]) > 0, f"H5 {s} HLC may worsen display MAE")
    for r in rows(tab, "transitions"):
        s = r["split"]
        test(int(r["both_reversed"])+int(r["fixed"]) == int(agg[s,"raw"]["message_inv"])
             and int(r["both_reversed"])+int(r["introduced"]) == int(agg[s,"corrected"]["message_inv"])
             and sum(int(x) for k, x in r.items() if k != "split") == int(agg[s,"raw"]["messages"]),
             f"Additional check, {s} calibration transitions")
    contrast = list(rows(tab, "mechanism"))
    test(len(contrast)==48 and all(int(r["difference_L0_minus_twice_L8"]) == 0 for r in contrast),
         "Exploratory 2:1 contrast across 48 seed/burst groups")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
