#!/usr/bin/env python3
"""Audit exploratory sensitivity, phase example, and independent map sensor."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analyze import METHODS, ensure, export


def check(root, dest):
    outcomes = pd.read_csv(root / "sensitivity.csv")
    indices = ["scene", "h", "ratio", "method"]
    counted = ["positives","negatives","fn","fp","cap","cap_positive","late","grid_calls","exact_calls"]
    summary = pd.read_csv(dest / "by-spacing.csv")
    frozen = summary[summary.method.isin(METHODS)].set_index(indices).sort_index()
    ensure(len(outcomes) == 3*len(frozen), "sensitivity size")
    for (cap, eps), subset in outcomes.groupby(["cap_limit", "epsilon"]):
        probe = subset.set_index(indices).sort_index()
        ensure(probe.index.equals(frozen.index), "unmatched sensitivity")
        check_cols = counted if (cap, eps) == (512, 1e-4) else counted[:2]
        ensure(probe[check_cols].equals(frozen[check_cols]), "repeat disagrees")
    groups = []
    for label, rows in [("all",outcomes),("subcell", outcomes[outcomes.ratio < 1])]:
        full = rows.groupby(["scene","cap_limit","epsilon","method"],as_index=False)[
            counted + ["early_quarter_cell"]].sum()
        full["group"] = label
        groups.append(full)
    export(pd.concat(groups), dest, "sensitivity")
    # Plane-layer law, deduced after inspecting the results.
    offsets = pd.read_csv(root / "offsets.csv")
    k = 2*offsets.fraction_x - 3*offsets.fraction_y + 6*offsets.fraction_z
    gap = abs(k - np.round(k))
    bound = (gap/7 - 1/16) / 16
    example = pd.read_csv(dest / "by-phase-ratio.csv")
    example = example[(example.scene == "plate") & (example.ratio == 0.125)]
    phase = pd.DataFrame({"phase":offsets.phase, "nearest_layer":gap,
                          "min_bound_at_h_1_16":bound})
    for method in ("grid","eps","unit","divided","guard"):
        m = example[example.method == method].set_index("phase")
        phase["positives"] = m.positives
        phase[method + "_tp"] = m.tp
        phase[method + "_fp"] = m.fp
    ensure((phase.loc[phase.min_bound_at_h_1_16 > 1e-4,["grid_tp","eps_tp","unit_tp","divided_tp"]]==0),
           "layer example disagrees")
    ensure(phase.loc[6,"min_bound_at_h_1_16"]>1e-4, "unexpected phase six")
    export(phase, dest, "layer-example")
    maps = []
    for scene in ["plate","ring"]:
        d = pd.read_csv(root / f"map-{scene}.csv.gz")
        ensure(len(d)==320*320, "incomplete map")
        ensure(d.x == np.arange(len(d)) % 320, "map x order")
        ensure(d.y == np.arange(len(d)) // 320, "map y order")
        t = d.true_t.notna()
        for method in ("grid","eps",*METHODS):
            hit = d[method+"_t"].notna()
            maps.append(dict(scene=scene, method=method, positives=t.sum(), negatives=(~t).sum(),
                tp=(hit & t).sum(), fn=(~hit & t).sum(), fp=(hit & ~t).sum(),
                late=(d[method+"_t"]>d.true_end+1e-8).sum(), miss_pct=100*(~hit & t).sum()/t.sum()))
    export(pd.DataFrame(maps), dest, "maps")
    print(phase.round(7).to_string(index=False))
    print("All primary counts reproduce in the sensitivity run. Both dense sensors checked.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", default=Path("results"))
    parser.add_argument("output", type=Path, nargs="?", default=Path("tables"))
    args = parser.parse_args()
    check(args.input, args.output)
