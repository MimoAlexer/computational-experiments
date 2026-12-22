#!/usr/bin/env python3
"""Rebuild all summaries from per-ray observations. No external data or services."""
from pathlib import Path
import argparse
import itertools

import numpy as np
import pandas as pd

METHODS = ("exact", "unit", "divided", "guard")
LEVELS = ("grid", "eps") + METHODS
H = (0.0625, 0.125, 0.25)
RATIOS = (0.125, 0.25, 0.5, 1.0, 2.0, 4.0)
SCENES = ("plate", "ring")
ANGLES = (0, 60, 82)
SIZE = 1600
BLOCK = SIZE * 8 * 3
KEY = ["scene", "h", "ratio", "phase", "angle", "method"]


def ensure(ok, msg):
    if not np.all(ok):
        raise RuntimeError(msg)


def export(frame, dest, name):
    frame.to_csv(dest / f"{name}.csv", index=False, float_format="%.12g", lineterminator="\n")


def count_block(scene, h, ratio, data, depths, paired, comparisons):
    ensure(len(data) == BLOCK and (data.scene == scene).all() and (data.h == h).all()
           and (data.ratio == ratio).all(), "unexpected block")
    ensure(data.phase.to_numpy() == np.repeat(np.arange(8), SIZE * 3), "phase order")
    ensure(data.angle.to_numpy() == np.tile(np.repeat(ANGLES, SIZE), 8), "angle order")
    ensure(data.x.to_numpy() == np.arange(BLOCK) % 40, "x order")
    ensure(data.y.to_numpy() == np.arange(BLOCK) // 40 % 40, "y order")
    truth = data.true_t.to_numpy()
    end = data.true_end.to_numpy()
    actual = np.isfinite(truth)
    zero = data.grid_t.notna().to_numpy()
    band = data.eps_t.notna().to_numpy()
    ensure(~zero | band, "strict zero without epsilon")
    ensure(actual == np.isfinite(end), "incomplete true interval")
    ensure((truth[actual] >= 0) & (end[actual] <= 6) & (end[actual] >= truth[actual]),
           "invalid interval")
    if scene == "plate":
        ensure(~zero | actual, "convexity failed")
    if scene == "plate" and ratio == 0.125:
        subset = data.phase == 6
        ensure(~band[subset] & ~data.unit_t.notna().to_numpy()[subset],
               "phase six should lose every ray")
    none = np.zeros(BLOCK, dtype=bool)
    records = []
    for method in LEVELS:
        depth = data[f"{method}_t"].to_numpy()
        hit = np.isfinite(depth)
        ensure((depth[hit] >= 0) & (depth[hit] <= 6), "depth outside ray")
        tp, fn, fp = actual & hit, actual & ~hit, ~actual & hit
        cap = crossed = skipped = neg = grid_calls = exact_calls = none
        if method in METHODS:
            status = data[f"{method}_status"]
            ensure(status.isin(["H", "E", "C"]), "unknown status")
            ensure((status == "H").to_numpy() == hit, "hit/status mismatch")
            cap = (status == "C").to_numpy()
            crossed, skipped, neg = [data[f"{method}_{k}"].to_numpy(dtype=bool)
                                     for k in ("cross", "skip", "neg")]
            grid_calls, exact_calls = [data[f"{method}_{k}"].to_numpy()
                                       for k in ("grid", "exact")]
            steps = np.maximum(grid_calls, exact_calls)
            ensure((steps > 0) & (steps <= 512), "iteration count")
            ensure(~cap | (steps == 512), "premature cap")
            ensure(~neg | hit, "unaccepted negative landing")
            if method != "unit":
                ensure(~crossed & ~neg & ~skipped, "safety bound violation")
            if method in ("unit", "divided"):
                ensure(~hit | band, "accepted without threshold crossing")
                ensure(~(zero & ~hit) | cap | skipped, "unexplained missed root")
            if method == "exact":
                ensure(~fn, "baseline lost a true hit")
        if method == "unit":
            paired[h, ratio] = (actual, hit, grid_calls, truth, end)
        if method == "guard":
            for ref in ["exact", "unit", "divided"]:
                other = data[ref + "_t"].notna().to_numpy()
                comparisons.append(dict(scene=scene, h=h, ratio=ratio, reference=ref,
                    fn_recovered=int((tp & ~other).sum()), tp_lost=int((fn & other).sum()),
                    fp_added=int((fp & ~other).sum()), fp_removed=int((~actual & ~hit & other).sum())))
        abs_err = np.abs(depth[tp] - truth[tp])
        depths.append((scene, ratio, method, h, abs_err))
        flags = dict(
            rays=np.ones(BLOCK, dtype=bool), positives=actual, negatives=~actual,
            tp=tp, fn=fn, fp=fp, tn=~actual & ~hit,
            no_zero_fn=fn & ~zero, no_band_fn=fn & ~band, band_only_fn=fn & ~zero & band,
            skipped_fn=fn & zero & skipped & ~cap, capped_root_fn=fn & zero & cap,
            unresolved_fn=fn & zero & ~cap & ~skipped,
            zero_fp=fp & zero, no_zero_fp=fp & ~zero,
            no_zero_tp=tp & ~zero, strict_missed=~hit & zero, strict_missed_cap=~hit & zero & cap,
            late=tp & (depth > end + 1e-8), late_strict=tp & (depth > end + 1e-8) & zero,
            depth_over_quarter_cell=tp & (np.abs(depth - truth) > h/4),
            cap=cap, cap_positive=cap & actual, crossed=crossed, skipped=skipped,
            negative=neg, grid_calls=grid_calls, exact_calls=exact_calls,
            near=data.near.to_numpy(),
        )
        sums = {k: v.reshape(24, SIZE).sum(axis=1) for k, v in flags.items()}
        frame = pd.DataFrame(sums)
        frame["scene"], frame["h"], frame["ratio"] = scene, h, ratio
        frame["phase"] = np.repeat(np.arange(8), 3)
        frame["angle"] = np.tile(ANGLES, 8)
        frame["method"] = method
        records.append(frame[KEY + list(flags)])
    return pd.concat(records, ignore_index=True)


def resample(scene, paired):
    rows = []
    for h, r in itertools.product(H[1:], RATIOS[:-1]):
        actual, coarse, c_calls, truth, end = paired[h, r]
        a2, fine, f_calls, t2, e2 = paired[h/2, r*2]
        ensure((a2 == actual) & np.isclose(truth, t2, equal_nan=True)
               & np.isclose(end, e2, equal_nan=True), "unpaired refinement")
        for i in range(24):
            sel = slice(i*SIZE, (i+1)*SIZE)
            a, c, f = actual[sel], coarse[sel], fine[sel]
            rows.append(dict(scene=scene, h=h, ratio=r, thickness=h*r,
                phase=i//3, angle=ANGLES[i%3], positives=a.sum(), negatives=(~a).sum(),
                coarse_fn=(a & ~c).sum(), fine_fn=(a & ~f).sum(),
                gained=(a & ~c & f).sum(), lost=(a & c & ~f).sum(),
                coarse_fp=(~a & c).sum(), fine_fp=(~a & f).sum(),
                coarse_calls=c_calls[sel].sum(), fine_calls=f_calls[sel].sum()))
    return pd.DataFrame(rows)


def add_rates(f):
    f = f.copy()
    for out, num, den in [
        ("miss_pct", "fn", "positives"), ("false_pct", "fp", "negatives"),
        ("absent_pct_of_fn", "no_zero_fn", "fn"), ("late_pct_of_tp", "late", "tp"),
        ("grid_per_ray", "grid_calls", "rays"), ("exact_per_ray", "exact_calls", "rays")
    ]:
        f[out] = f[num].div(f[den].replace(0, np.nan)) * (100 if "pct" in out else 1)
    return f


def pool(f, grouping):
    return add_rates(f.groupby(grouping, as_index=False, sort=True)[list(f.columns[len(KEY):])].sum())


def check_timing(root, scene, cells):
    d = pd.read_csv(root / f"time-{scene}.csv")
    expected = cells[(cells.h == 0.125) & cells.ratio.isin([0.5, 2.]) & (cells.phase == 0)
                     & cells.method.isin(METHODS)]
    ensure(len(d) == 8 * 4 * 3 * 2 and d.elapsed_ns.gt(0).all(), "timing row count")
    ensure(d.groupby(["ratio", "angle", "method", "slot"]).size() == 2, "unbalanced slots")
    joined = d.merge(expected, on=KEY, suffixes=("_timed", "_raw"), validate="many_to_one")
    ensure(len(joined) == len(d), "unmatched timing rows")
    ensure(joined.hits == 16 * (joined.tp + joined.fp), "timed hits differ")
    for k in ("rays", "grid_calls", "exact_calls"):
        ensure(joined[k + "_timed"] == 16 * joined[k + "_raw"], f"timed {k} differ")
    agg = d.groupby(["scene", "ratio", "round", "method"], as_index=False)[
        ["elapsed_ns", "rays", "grid_calls", "exact_calls"]].sum()
    agg["ns_per_ray"] = agg.elapsed_ns / agg.rays
    agg["grid_per_ray"] = agg.grid_calls / agg.rays
    agg["exact_per_ray"] = agg.exact_calls / agg.rays
    base = agg[agg.method == "unit"][["scene", "ratio", "round", "ns_per_ray"]].rename(
        columns={"ns_per_ray":"ns_base"})
    agg = agg.merge(base, on=["scene", "ratio", "round"], validate="many_to_one")
    agg["relative"] = agg.ns_per_ray / agg.ns_base
    return agg


def run(root, dest):
    dest.mkdir(exist_ok=True, parents=True)
    frames, timing, refinements, depths, comparisons = [], [], [], [], []
    for scene in SCENES:
        paired = {}
        data = pd.read_csv(root / f"{scene}.csv.gz", chunksize=BLOCK)
        for (h, ratio), chunk in zip(itertools.product(H, RATIOS), data, strict=True):
            frames.append(count_block(scene, h, ratio, chunk, depths, paired, comparisons))
        refinements.append(resample(scene, paired))
        timing.append(check_timing(root, scene, pd.concat(frames)))
    cells = pd.concat(frames, ignore_index=True)
    ensure(cells.tp + cells.fn == cells.positives, "positive ledger")
    ensure(cells.tn + cells.fp == cells.negatives, "negative ledger")
    ensure(cells.fn == cells.no_zero_fn + cells.skipped_fn + cells.capped_root_fn
           + cells.unresolved_fn, "miss ledger")
    ensure(cells.fn == cells.no_band_fn + cells.band_only_fn + cells.fn - cells.no_zero_fn,
           "epsilon ledger")
    export(add_rates(cells), dest, "conditions")
    for keys, name in [
        (["scene","ratio","method"],"by-ratio"),
        (["scene","ratio","angle","method"],"by-view"),
        (["scene","h","ratio","angle","method"],"by-spacing-view"),
        (["scene","h","ratio","method"],"by-spacing"),
        (["scene","ratio","phase","method"],"by-phase-ratio")
    ]:
        export(pool(cells, keys), dest, name)
    heads, phase_rows, errors = [], [], []
    for group, predicate in (("all", lambda r: r > 0), ("subcell", lambda r: r < 1),
                             ("one_or_more", lambda r: r >= 1)):
        selected = cells[predicate(cells.ratio)]
        totals = pool(selected, ["scene", "method"])
        phases = pool(selected, ["scene", "phase", "method"])
        totals["group"] = group
        phases["group"] = group
        spread = phases.groupby(["scene","method"], as_index=False).agg(
            phase_min_pct=("miss_pct","min"), phase_max_pct=("miss_pct","max"))
        heads.append(totals.merge(spread, on=["scene", "method"]))
        phase_rows.append(phases)
        for scene, method in itertools.product(SCENES, LEVELS):
            series = [(e, h) for s, r, m, h, e in depths
                      if (s, m) == (scene, method) and predicate(r)]
            world = np.concatenate([e for e, h in series])
            fractional = np.concatenate([e/h for e, h in series])
            errors.append(dict(scene=scene, group=group, method=method, paired_hits=len(world),
                median_abs=np.median(world), p95_abs=np.quantile(world, 0.95),
                max_abs=world.max(), median_cells=np.median(fractional),
                p95_cells=np.quantile(fractional, 0.95), max_cells=fractional.max()))
    headline = pd.concat(heads).merge(pd.DataFrame(errors), on=["scene","method","group"])
    ensure(headline.tp == headline.paired_hits, "depth denominator")
    export(headline, dest, "summary")
    export(pd.concat(phase_rows), dest, "phases")
    export(pd.DataFrame(comparisons), dest, "guard-pairs")
    refine = pd.concat(refinements)
    ensure(refine.coarse_fn - refine.fine_fn == refine.gained - refine.lost, "refinement ledger")
    export(refine, dest, "refinement")
    short = refine[refine.ratio < 1].groupby("scene", as_index=False)[
        list(refine.columns[6:])].sum()
    short["coarse_pct"] = 100 * short.coarse_fn / short.positives
    short["fine_pct"] = 100 * short.fine_fn / short.positives
    export(short, dest, "refinement-subcell")
    times = pd.concat(timing, ignore_index=True)
    export(times, dest, "timing-rounds")
    report = times.groupby(["scene","ratio","method"], as_index=False).agg(
        ns_median=("ns_per_ray", "median"), ns_q1=("ns_per_ray", lambda x:x.quantile(.25)),
        ns_q3=("ns_per_ray", lambda x:x.quantile(.75)), relative_median=("relative","median"),
        relative_q1=("relative",lambda x:x.quantile(.25)),
        relative_q3=("relative",lambda x:x.quantile(.75)),
        grid_per_ray=("grid_per_ray","first"), exact_per_ray=("exact_per_ray","first"))
    export(report, dest, "timing")
    print(headline[headline.group == "subcell"][["scene","method","positives","fn","miss_pct",
        "no_zero_fn","fp","late","cap","p95_cells"]].to_string(index=False))
    print(short.to_string(index=False))
    print(report.round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", default=Path("results"))
    parser.add_argument("output", type=Path, nargs="?", default=Path("tables"))
    args = parser.parse_args()
    run(args.input, args.output)
