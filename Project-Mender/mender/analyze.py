"""Audit ledgers, then compute paired estimates without resampling individual rows."""
from __future__ import annotations
import csv
import io
import json
from pathlib import Path
from statistics import NormalDist
import numpy as np

from .runner import HEADER, POLICIES, ROOT, atomic, check, sha

Z = NormalDist().inv_cdf(.975)
Z3 = NormalDist().inv_cdf(1 - .05/6)
B = 5000
BOOT_SEED = 712289
IDX = {p: i for i, p in enumerate(POLICIES)}
STUDIES = ("pilot", "main", "sweep", "sensitivity", "move")


def table(path, rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: (f"{v:.10g}" if isinstance(v, (float, np.floating)) else v)
                         for k, v in row.items()})
    atomic(path, buf.getvalue().encode())


def cases_at(path):
    """Read one scenario block at a time. Check the manifest, order and seed pairing."""
    plan_bytes = (path/"plan.json").read_bytes()
    receipt = json.loads((path/"receipt.json").read_text())
    check(sha(plan_bytes) == receipt["plan_sha256"], f"plan mismatch in {path}")
    check(sha((path/"trials.csv").read_bytes()) == receipt["sha256"], f"data mismatch in {path}")
    plan = json.loads(plan_bytes)
    cfg = plan["config"]
    size = cfg["pairs"]
    check(plan["policies"] == list(POLICIES), "unexpected policy order")
    check(receipt["rows"] == len(plan["case_order"])*size*len(POLICIES), "invalid count")
    with (path/"trials.csv").open(newline="") as f:
        reader = csv.reader(f)
        check(next(reader) == list(HEADER), "wrong headers")
        for name in plan["case_order"]:
            data = np.empty((size, len(POLICIES), 7), dtype=np.int64)
            for i in range(size):
                seed = str(cfg["seed"]+i)
                for j, pol in enumerate(POLICIES):
                    row = next(reader)
                    check(row[:3] == [name, seed, pol], "broken pairing")
                    data[i, j] = row[3:]
            pars = {**cfg["base"], **cfg["cases"][name]}
            yield name, pars, dict(zip(HEADER[3:], data.transpose(2, 0, 1)))
        check(next(reader, None) is None, "extra rows")


def wilson(v):
    n, p = len(v), np.mean(v)
    scale = 1 + Z**2/n
    centre = (p + Z**2/(2*n))/scale
    half = Z*np.sqrt(p*(1-p)/n + Z**2/(4*n*n))/scale
    return max(0., centre-half), min(1., centre+half)


def interval(v, z=Z):
    mu, half = v.mean(), z*v.std(ddof=1)/np.sqrt(len(v))
    return mu-half, mu+half


def bootstrap(values):
    """Paired percentile bootstrap. A column can be a policy, outcome or scenario."""
    rng = np.random.default_rng(BOOT_SEED)
    n = len(values)
    # Blocked bootstrap weights keep memory bounded. Same row weights in all columns.
    output = []
    for start in range(0, B, 100):
        count = min(100, B-start)
        ix = rng.integers(0, n, (count, n))
        weights = np.array([np.bincount(i, minlength=n) for i in ix], dtype=float)
        output.append(weights @ values / n)
    return np.vstack(output)


def summarize(study, directory):
    summaries, contrasts, curve, halves = [], [], [], []
    joint = {}
    comparison = [(k, "random") for k in POLICIES if k != "random"]
    comparison += [("focus_strata", "strata"), ("focus_strata", "focus"),
                   ("focus", "hedge"), ("hedge", "strata")]
    for name, p, data in cases_at(directory):
        h, cells, k = p["horizon"], 2*p["n"]**2, p["budget"]
        scores = data["first"] - 1
        survival = (scores == h).astype(float)
        damage = data["damaged"] / cells
        n = len(scores)
        check((scores >= scores[:, :1]).all() and (scores <= h).all(), "bare time")
        check((damage <= damage[:, :1]).all(), "bare area")
        check((data["spent"] <= k).all(), "stock")
        if study == "main":
            joint[name] = (scores, survival)
        for j, pol in enumerate(POLICIES):
            mu = scores[:, j]
            lo, hi = interval(mu)
            wl, wh = wilson(survival[:, j])
            footprint = data["nominal"][:, j].sum()
            summaries.append(dict(
                case=name, policy=pol, pairs=n, budget=k if j else 0,
                mean_free=mu.mean(), low=lo, high=hi, sd=mu.std(ddof=1),
                survivors=int(survival[:, j].sum()), survival=survival[:, j].mean(),
                wilson_low=wl, wilson_high=wh, final_damage=damage[:, j].mean(),
                spent_half=data["spent_half"][:, j].mean(), spent=data["spent"][:, j].mean(),
                erased_area_events=data["erased"][:, j].mean()/cells,
                overlap_share=(data["overlap"][:, j].sum()/footprint if footprint else ""),
                erased_share=(data["erased"][:, j].sum()/footprint if footprint else "")))
            if study == "main":
                for t in range(h+1):
                    curve.append(dict(case=name, policy=pol, event=t,
                                      survival=np.mean(mu>=t), count=np.sum(mu>=t)))
        for a, b in comparison:
            ia, ib = IDX[a], IDX[b]
            d = scores[:, ia] - scores[:, ib]
            ds = 100*(survival[:, ia]-survival[:, ib])
            da = 100*(damage[:, ia]-damage[:, ib])
            lo, hi = interval(d)
            ls, hs = interval(ds)
            la, ha = interval(da)
            primary = (study == "main" and name in ("edge", "opposite", "uniform")
                       and a == "focus" and b == "random")
            bl, bh = interval(d, Z3) if primary else ("", "")
            contrasts.append(dict(
                case=name, policy=a, comparator=b, pairs=n,
                delta_free=d.mean(), low=lo, high=hi, family_low=bl, family_high=bh,
                win=int(np.sum(d>0)), tie=int(np.sum(d==0)), loss=int(np.sum(d<0)),
                delta_survival_pp=ds.mean(), survival_low=ls, survival_high=hs,
                only_policy_survives=int(np.sum(ds>0)), only_comparator_survives=int(np.sum(ds<0)),
                delta_area_pp=da.mean(), area_low=la, area_high=ha,
                less_damage_earlier_loss=int(np.sum((da<0) & (d<0)))))
            if study == "main":
                early = np.minimum(scores[:, ia], h//2) - np.minimum(scores[:, ib], h//2)
                halves.append(dict(case=name, policy=a, comparator=b, first_half=early.mean(),
                                   second_half=(d-early).mean(), delta=d.mean()))
    table(directory/"summary.csv", summaries)
    table(directory/"contrasts.csv", contrasts)
    if study == "main":
        table(directory/"curves.csv", curve)
        table(directory/"halves.csv", halves)
        main_bootstrap(joint, directory)


def main_bootstrap(joint, directory):
    values = {}
    for name, (t, s) in joint.items():
        for pol in ("strata", "hedge", "focus", "focus_strata"):
            for key, x in (("events", t), ("survival_pp", 100*s)):
                values[name, pol, key] = x[:, IDX[pol]]-x[:, IDX["random"]]
    samples = bootstrap(np.column_stack(list(values.values())))
    means = {k: v.mean() for k, v in values.items()}
    draws = dict(zip(values, samples.T))
    estimates = []
    for (name, pol, metric), v in draws.items():
        low, high = np.quantile(v, [.025, .975])
        estimates.append(dict(case=name, policy=pol, metric=metric,
                              difference=means[name, pol, metric], low=low, high=high,
                              resamples=B, bootstrap_seed=BOOT_SEED))
    table(directory/"bootstrap.csv", estimates)
    # Probability of choosing one of two complete exposure histories. This is
    # distinct from choosing a biased or uniform location for each scratch.
    rows = []
    for metric in ("events", "survival_pp"):
        for a, b in (("focus", "random"), ("hedge", "random"), ("focus", "hedge"),
                     ("focus_strata", "strata")):
            def diff(obj, case):
                return obj[case, a, metric] - (0 if b == "random" else obj[case, b, metric])
            hit, miss = diff(means, "edge"), diff(means, "opposite")
            draw_hit, draw_miss = diff(draws, "edge"), diff(draws, "opposite")
            with np.errstate(divide="ignore", invalid="ignore"):
                q = -draw_miss/(draw_hit-draw_miss)
            interior = (q>=0) & (q<=1) & np.isfinite(q)
            low, high = np.quantile(q[interior], [.025,.975]) if interior.any() else ("", "")
            rows.append(dict(metric=metric, policy=a, comparator=b, aligned=hit,
                             relocated=miss, break_even=-miss/(hit-miss),
                             low=low, high=high, interior_draws=int(interior.sum())))
    table(directory/"mixtures.csv", rows)


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT/"results")
    parser.add_argument("--only", choices=STUDIES)
    args = parser.parse_args()
    seen = set()
    for study in ([args.only] if args.only else STUDIES):
        path = args.root/study
        cfg = json.loads((path/"plan.json").read_text())["config"]
        seeds = set(range(cfg["seed"], cfg["seed"]+cfg["pairs"]))
        check(not seeds & seen, f"seed reuse across studies at {study}")
        seen.update(seeds)
        summarize(study, path)
        print(f"Verified and summarized {study}", flush=True)


if __name__ == "__main__":
    main()
