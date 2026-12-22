#!/usr/bin/env python3
"""Regenerate all result tables from raw CSVs. Only the Python standard library."""
import csv
import sys
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

METHODS = ("raw", "corrected", "lamport", "hlc", "raw_hlc")
FACTORS = ("skew_ms", "drift_ppm", "calibration_ms", "link_ms", "burst", "step_ms")
SUMS = ("events causal causal_inv causal_ties messages message_inv message_ties "
        "locals local_inv local_ties concurrent concurrent_ties concurrent_distinct_time "
        "concurrent_inv abs_sum_us").split()


def read(folder, file):
    with (folder / file).open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def write(folder, file, records):
    rows = iter(records)
    first = next(rows)
    with (folder / file).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(first), lineterminator="\n")
        w.writeheader()
        w.writerow(first)
        w.writerows(rows)


def ratio(a, b, multiplier=100):
    return f"{a*multiplier/b:.6f}" if b else ""


def nearest_rank(histogram, percentile):
    count = (sum(histogram.values()) * percentile + 99) // 100
    for value, n in sorted(histogram.items()):
        count -= n
        if count <= 0:
            return value
    raise ValueError("no observations")


def groups(r):
    """The controls below can overlap. No control is used to weight a split."""
    s, d, c, l, b, j = (r[k] for k in FACTORS)
    yield "split", ()
    yield "seed", (r["seed"],)
    yield "cells", (s, d, c, l, b, j)
    for k in FACTORS:
        yield "marginals", (k, r[k])
    if c == d == j == 0:
        yield "controls", ("fixed_offsets_only",)
        if s > 0:
            yield "controls", ("nonzero_fixed_only",)
    if s == d == j == 0 and c != 0:
        yield "controls", ("perfect_wall_bad_calibration",)
        yield "controls", (f"perfect_wall_bad_calibration_L{l}",)
    if s == c == j == 0 and d == 500:
        yield "controls", (f"drift_only_500_L{l}",)
    if s == c == d == 0 and j:
        yield "controls", (f"step_only_{j}",)
    if d == j == 0 and abs(c) == 8:
        yield "controls", (f"calibration_L{l}_any_S",)
    if s == c == d == j == 0:
        yield "controls", ("perfect_wall_symmetric",)


def measure_events(folder, specs):
    """Pooled error distributions and direction-specific message changes."""
    hist = defaultdict(Counter)
    transitions = defaultdict(Counter)
    strict = defaultdict(Counter)
    for trace, block in groupby(read(folder, "events.csv"), lambda r: r["trace"]):
        split = specs[trace]["split"]
        if split == "exact":
            continue
        clocks = []
        for r in block:
            t = int(r["true_us"])
            raw, corrected = int(r["raw_us"]), int(r["corrected_us"])
            for m, v in (("raw", raw), ("corrected", corrected),
                         ("hlc", int(r["hlc_us"])), ("raw_hlc", int(r["raw_hlc_us"]))):
                hist[split, m][abs(v-t)] += 1
            tie = int(r["node"]), int(r["seq"])
            current = ((raw, *tie), (corrected, *tie))
            msg = int(r["msg"])
            if msg >= 0:
                before = clocks[msg]
                inv = [a > b for a, b in zip(before, current)]
                label = ("both_ok", "introduced", "fixed", "both_reversed")[2*inv[0]+inv[1]]
                transitions[split][label] += 1
                for m, send, recv in zip(("raw", "corrected"), before, current):
                    c = strict[split, m]
                    c["strict"] += int(send[0] > recv[0])
                    c["tie_reversed"] += int(send[0] == recv[0] and send > recv)
                    c["tie_preserved"] += int(send[0] == recv[0] and send < recv)
            clocks.append(current)
    return hist, transitions, strict


def result(method, counts):
    row = {"method": method, "traces": counts["traces"],
           **{k: counts[k] for k in SUMS}, "traces_with_message_inv": counts["bad_message"],
           "traces_with_local_inv": counts["bad_local"],
           "traces_with_causal_inv": counts["bad_causal"]}
    for name, den in [("message", "messages"), ("local", "locals"),
                      ("causal", "causal"), ("concurrent", "concurrent_distinct_time")]:
        row[name + "_inv_pct"] = ratio(counts[name + "_inv"], counts[den])
    row["concurrent_share_pct"] = ratio(counts["concurrent"], counts["concurrent"]+counts["causal"])
    row["native_concurrent_tie_pct"] = ratio(counts["concurrent_ties"], counts["concurrent"])
    if method == "lamport":
        row["abs_sum_us"] = row["mae_ms"] = ""
    else:
        row["mae_ms"] = ratio(counts["abs_sum_us"], counts["events"]*1000, 1)
    return row


def main(folder, dest):
    dest.mkdir()
    specs = {r["trace"]: {k: int(v) if k in FACTORS or k == "seed" else v
                          for k, v in r.items()} for r in read(folder, "traces.csv")}
    hist, transitions, strict = measure_events(folder, specs)
    aggregates = defaultdict(Counter)
    pairs, mechanisms = defaultdict(Counter), defaultdict(Counter)
    for trace, block in groupby(read(folder, "metrics.csv"), lambda r: r["trace"]):
        spec = specs[trace]
        split, step = spec["split"], spec["step_ms"]
        if split == "exact":
            continue
        rows = {r["method"]: {k: int(r[k] or 0) for k in SUMS} for r in block}
        for kind, key in groups(spec):
            for m in METHODS:
                vals = rows[m]
                total = aggregates[kind, split, key, m]
                total.update(vals)
                total["traces"] += 1
                for x in ("message", "local", "causal"):
                    total["bad_"+x] += int(vals[x+"_inv"] > 0)
        for bucket in ("all", str(step)):
            counts = pairs[split, bucket]
            counts["traces"] += 1
            for target, source, metric, title in [
                ("hlc", "corrected", "abs_sum_us", "hlc_mae"),
                ("raw_hlc", "raw", "abs_sum_us", "raw_hlc_mae"),
                ("corrected", "raw", "message_inv", "calibration_reversals"),
                ("hlc", "lamport", "concurrent_inv", "hlc_vs_lamport_chronology"),
            ]:
                diff = rows[target][metric] - rows[source][metric]
                direction = "better" if diff < 0 else "worse" if diff > 0 else "equal"
                counts[title+"_"+direction] += 1
        # Additional exact check, suggested by design review. With exact clocks
        # and |C|=8, a 16 ms differential spans both L=0 legs, only one L=8 leg.
        if (spec["drift_ppm"] == step == spec["skew_ms"] == 0
                and abs(spec["calibration_ms"]) == 8):
            group = (split, spec["seed"], spec["burst"])
            mechanisms[group][spec["link_ms"]] += rows["corrected"]["message_inv"]
            if rows["corrected"]["message_ties"]:
                raise ValueError("no native ties expected for the calibration contrast")

    labels = {"split": (), "seed": ("seed",), "cells": FACTORS,
              "marginals": ("factor", "level"), "controls": ("condition",)}

    def results(kind):
        for (table, split, key, m), total in aggregates.items():
            if kind != table:
                continue
            row = {"split": split, **dict(zip(labels[table], key)), **result(m, total)}
            if table == "split":
                row.update(p95_ms="", max_ms="", strict_message_inv="",
                           message_ties_reversed="", message_ties_preserved="")
                if m != "lamport":
                    h = hist[split, m]
                    if (sum(h.values()) != row["events"] or
                            sum(k*v for k, v in h.items()) != row["abs_sum_us"]):
                        raise ValueError(f"{split} {m}: event and metric sums differ")
                    row["p95_ms"] = f"{nearest_rank(h,95)/1000:.3f}"
                    row["max_ms"] = f"{max(h)/1000:.3f}"
                if m in ("raw", "corrected"):
                    q = strict[split, m]
                    row["strict_message_inv"] = q["strict"]
                    row["message_ties_reversed"] = q["tie_reversed"]
                    row["message_ties_preserved"] = q["tie_preserved"]
                    if (q["strict"] + q["tie_reversed"] != row["message_inv"]
                            or q["tie_reversed"] + q["tie_preserved"] != row["message_ties"]):
                        raise ValueError("strict/tie decomposition failed")
            yield row
    for table in labels:
        write(dest, table+".csv", results(table))
    titles = ("hlc_mae", "raw_hlc_mae", "calibration_reversals", "hlc_vs_lamport_chronology")
    write(dest, "paired.csv", ({"split": split, "step_ms": step, "traces": counts["traces"],
                                **{f"{name}_{d}": counts[f"{name}_{d}"] for name in titles
                                   for d in ("better", "equal", "worse")}}
                               for (split, step), counts in pairs.items()))
    write(dest, "transitions.csv",
          ({"split": split, **{k: c[k] for k in ("both_ok", "fixed", "introduced", "both_reversed")}}
           for split, c in transitions.items()))
    write(dest, "mechanism.csv", ({"split": split, "seed": seed, "burst": b,
                                    "reversed_L0": v[0], "reversed_L8": v[8],
                                    "difference_L0_minus_twice_L8": v[0]-2*v[8]}
                                   for (split, seed, b), v in mechanisms.items()))
    print(f"Aggregated {len(specs)-3} sweep traces. Exact fixtures excluded.")
    print("Additional paired calibration checks:", len(mechanisms),
          "departures from 2:1 identity:", sum(v[0] != 2*v[8] for v in mechanisms.values()))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
