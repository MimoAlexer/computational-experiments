#!/usr/bin/env python3
"""Reconstruct the published summaries from the raw CSVs with the Python stdlib.

Checks all shared shift IDs, all periodic lattice estimates, all primary
moments and tails, all pooled summaries, fixed placements, displayed point
coordinates and every recorded worst-case replay. Optionally recompute the
paired bootstrap too. No files are written.
"""
import argparse
import csv
import math
from itertools import groupby
from pathlib import Path
from statistics import mean

METHODS = ("grid", "iid", "jitter")
SIDES = (10, 15, 20, 25, 30, 40, 50, 75, 100)
TRIALS = 2048
MASK = 2**64 - 1
G = 0x9e3779b97f4a7c15


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(observed, expected, label="value"):
    if not math.isclose(float(observed), expected, rel_tol=2e-11, abs_tol=2e-13):
        raise ValueError(f"{label}: {observed} vs {expected}")


def words(seed, stage, case_id, n, kind, trial):
    counter = int.from_bytes(bytes([stage, case_id, n, kind]) +
                             trial.to_bytes(2, "big") + bytes(2), "big")
    z = (seed + G * counter) & MASK
    for _ in range(65536):
        v = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9 & MASK
        v = (v ^ (v >> 27)) * 0x94d049bb133111eb & MASK
        yield v ^ (v >> 31)
        z = (z + G) & MASK


def uniforms(*args):
    return (((v >> 20) + .5) / 2**44 for v in words(*args))


def points(method, n, rng):
    for i in range(n*n):
        if method == "iid":
            yield next(rng), next(rng)
        else:
            u, v = (.5, .5) if method == "grid" else (next(rng), next(rng))
            yield ((i % n) + u)/n, ((i // n) + v)/n


def predicate(case, dx, dy, phase):
    family = case["family"]
    if family == "stripe":
        a, b, d = int(case["a"]), int(case["b"]), float(case["duty"])
        return lambda x, y: (a*x + b*y + phase) % 1 < d
    center = complex(.5+dx, .5+dy)
    if family == "rectangle":
        theta = -math.radians(float(case["angle_deg"]))
        rot = complex(math.cos(theta), math.sin(theta))
        w, h = float(case["width"]), float(case["height"])

        def inside(x, y):
            local = (complex(x, y) - center) * rot
            return 2*abs(local.real) < w and 2*abs(local.imag) < h
        return inside
    ro, ri = float(case["radius"]), float(case["inner"])
    return lambda x, y: ri <= abs(complex(x, y)-center) < ro


def check_ci(row, col, values, root=False):
    k = len(values)
    mu = math.fsum(values)/k
    transform = (lambda x: math.sqrt(max(0, x))) if root else float
    close(row[col], transform(mu), col)
    if k == 1:
        require(row[col+"_lo"] == row[col+"_hi"] == "", "Fixed grid has no interval")
        return
    delta = 1.95996398454 * math.sqrt(math.fsum((x-mu)**2 for x in values)/(k*(k-1)))
    close(row[col+"_lo"], transform(mu-delta), col+"_lo")
    close(row[col+"_hi"], transform(mu+delta), col+"_hi")


def check_stats(row, signed, mse=None):
    require(len(signed) == int(row["trials"]), "Incorrect trial count")
    check_ci(row, "bias", signed)
    check_ci(row, "rmse", [e*e for e in signed] if mse is None else mse, True)


def check_bootstrap(rows, stage, seed, pooled, full):
    pairs = [(0, 1), (0, 2), (2, 1)]
    require(len(rows) == len(pairs), "Expected three paired contrasts")
    rms = [math.sqrt(mean(col)) for col in pooled]
    diffs = [[], [], []]
    if full:
        for k in range(4000):
            stream = words(seed, stage, 0, 100, 7, k)
            ids = [next(stream) >> 53 for _ in range(TRIALS)]
            vals = [math.sqrt(math.fsum(col[i] for i in ids)/TRIALS) for col in pooled]
            for out, (i, j) in zip(diffs, pairs):
                out.append(vals[i]-vals[j])
    for row, (i, j), sample in zip(rows, pairs, diffs):
        require(row["method_a"] == METHODS[i] and row["method_b"] == METHODS[j]
                and row["n"] == "100" and row["bootstrap_reps"] == "4000", "Contrast IDs")
        close(row["rmse_a_minus_b"], rms[i]-rms[j])
        if full:
            sample.sort()
            close(row["lo"], sample[99])
            close(row["hi"], sample[3899])


def audit(path, full):
    def read(name):
        with (path/(name+".csv")).open(newline="", encoding="utf-8") as f:
            yield from csv.DictReader(f)

    def keyed(name, keys):
        out = {}
        for row in read(name):
            key = tuple(row[k] for k in keys.split())
            require(key not in out, f"Duplicate {name} {key}")
            out[key] = row
        return out

    run, = read("run")
    stage = {"main": 1, "holdout": 2}[run["stage"]]
    seed = int(run["seed"], 0)
    cases = {r["case"]: r for r in read("cases")}
    require(len(cases) == int(run["case_count"]) == (36 if stage==1 else 3), "Case count")
    require(len(cases)*TRIALS*len(SIDES) == int(run["random_scenes"]), "Scene count")
    require(3*len(cases)*TRIALS*sum(n*n for n in SIDES) == int(run["random_point_tests"]),
            "Total point budget")
    scenes = []
    for j, row in enumerate(read("scenes")):
        require(int(row["trial"]) == j, "Bad scene index")
        rng = uniforms(seed, stage, 0, 0, 0, j)
        s = (.2*(next(rng)-.5), .2*(next(rng)-.5), next(rng))
        require(tuple(float(row[k]) for k in ("dx","dy","phase")) == s, "Bad scene coordinates")
        scenes.append(s)
    require(len(scenes) == int(run["shifts"]) == TRIALS, "Shift count")
    summaries = keyed("summary", "case n method")
    worst = keyed("worst", "case n method")
    pooled = keyed("pooled", "family n method")
    laws = keyed("stripe_law", "case n")
    sums = {}
    row_count = 0
    replay_count = 0
    for (name, side), group in groupby(read("trials"), lambda r:(r["case"],r["n"])):
        n, case = int(side), cases[name]
        fam, area, case_id = case["family"], float(case["area"]), int(case["id"])
        require(n in SIDES, "Unexpected side")
        samples = list(group)
        require(len(samples) == TRIALS and all(i == int(x["trial"]) for i,x in enumerate(samples)),
                "Bad raw trial sequence")
        row_count += len(samples)
        if fam == "stripe":
            a,b = int(case["a"]), int(case["b"])
            m = n // math.gcd(a, b, n)
            q, rem = divmod(round(area*100)*m, 100)
            law = laws.pop((name,side))
            require([int(law[k]) for k in ("m","low_hits","high_hits")] ==
                    [m, q*n*n//m, (q+(rem>0))*n*n//m], "Lattice extrema")
            close(law["prob_strict_upper"], rem/100)
            close(law["exact_grid_rmse"], math.sqrt(rem*(100-rem))/(100*m))
            for raw, (_,_,phase) in zip(samples, scenes):
                # Fractional offset of the first residue, in units of 1/m.
                offset = ((phase+(a+b)/(2*n))*m) % 1
                expected = (q+(offset < rem/100))*n*n//m
                require(int(raw["grid"]) == expected, f"Wrong stripe count {name}, {side}")
        for k, method in enumerate(METHODS):
            key = name, side, method
            row = summaries.pop(key)
            require(row["family"] == fam, "Wrong family")
            hits = [int(x[method]) for x in samples]
            require(all(0 <= h <= n*n for h in hits), "Hit count out of range")
            e = [h/(n*n)-area for h in hits]
            check_stats(row, e)
            abs_e = [abs(x) for x in e]
            close(row["mae"], math.fsum(abs_e)/TRIALS)
            close(row["p95_abs"], sorted(abs_e)[math.ceil(.95*TRIALS)-1])
            close(row["rate_ge_10pp"], sum(x >= .1-1e-14 for x in abs_e)/TRIALS)
            j = max(range(TRIALS), key=abs_e.__getitem__)
            w = worst.pop(key)
            close(row["max_abs"], abs_e[j])
            require(j == int(row["worst_trial"]) == int(w["trial"]) and
                    hits[j] == int(w["hits"]), "Worst placement")
            close(w["error"], e[j])
            close(w["estimate"], hits[j]/(n*n))
            close(w["area"], area)
            close(w["abs_error"], abs_e[j])
            if fam == "stripe":
                close(w["phase"], scenes[j][2])
            else:
                close(w["dx"], scenes[j][0])
                close(w["dy"], scenes[j][1])
            if k:
                require(int(w["stream_base"], 0) ==
                        (stage<<56 | case_id<<48 | n<<40 | k<<32 | j<<16), "Worst RNG stream")
            else:
                require(not w["stream_base"], "Unexpected RNG ID")
            inside = predicate(case, *scenes[j])
            rng = uniforms(seed, stage, case_id, n, k, j)
            replay = sum(inside(x,y) for x,y in points(method,n,rng))
            require(replay == hits[j], f"Worst-case replay {key}, {j}")
            replay_count += 1
            key_pool = fam,side,method
            if key_pool not in sums:
                sums[key_pool] = ([], [])
            sums[key_pool][0].append(e)
            sums[key_pool][1].append([x*x for x in e])
    require(not summaries and not worst and not laws, "Summary or law rows left over")
    require(row_count == int(run["random_scenes"]), "Raw row count")
    boot_family = "disk" if stage == 1 else "annulus"
    cols = {}
    for key, (errors, squares) in sums.items():
        row = pooled.pop(key)
        require(len(errors) == int(row["cases"]), "Pooled weight count")
        signed = [math.fsum(x)/len(errors) for x in zip(*errors)]
        mse = [math.fsum(x)/len(errors) for x in zip(*squares)]
        check_stats(row, signed, mse)
        if key[:2] == (boot_family,"100"):
            cols[key[2]] = mse
    require(not pooled, "Extra family summary")
    check_bootstrap(list(read("contrasts")), stage, seed, [cols[k] for k in METHODS], full)
    fixed = keyed("fixed", "case scene method")
    expected_points = {}
    fixed_count = 0
    for (name,scene), group in groupby(read("fixed_trials"), lambda r:(r["case"],r["scene"])):
        samples = list(group)
        require(len(samples) == int(run["fixed_trials"]) == 1024 and
                all(int(r["trial"]) == i and r["n"] == "25" for i,r in enumerate(samples)), "Fixed draws")
        fixed_count += len(samples)
        case = cases[name]
        phase = (.037, .637)[int(scene)]
        inside = predicate(case, 0, 0, phase)
        for k, method in enumerate(METHODS):
            row = fixed.pop((name, scene, method))
            if case["family"] == "stripe":
                close(row["phase"], phase)
            rng = uniforms(seed, stage, int(case["id"]), 25, 2+2*int(scene)+k, 0)
            xy = [(x,y,int(inside(x,y))) for x,y in points(method,25,rng)]
            count = sum(p[2] for p in xy)
            counts = [count] if k == 0 else [int(r[method]) for r in samples]
            require(counts[0] == count, f"Fixed replay {name}, {scene}, {method}")
            check_stats(row, [h/625-float(case["area"]) for h in counts])
            if name in {"disk_2","rect_2_01","rect_2_45","ring_2","stripe_25_0_20","stripe_24_7_20"}:
                expected_points[name, scene, method] = xy
    require(not fixed, "Fixed scene data incomplete")
    for key, group in groupby(read("points"), lambda r:(r["case"],r["scene"],r["method"])):
        observed = list(group)
        require(len(observed) == 625, "Point export incomplete")
        for i, (r,(x,y,hit)) in enumerate(zip(observed,expected_points.pop(key))):
            require(int(r["index"]) == i and int(r["hit"]) == hit and r["trial"] == "0", "Point index")
            close(r["x"], x)
            close(r["y"], y)
    require(not expected_points, "Missing point cloud")
    print(f'{run["stage"]}: {row_count:,} random rows, {fixed_count:,} fixed draws per random method, '
          f'{replay_count:,} worst-case replays. All summaries and point exports verified.'
          + (" Paired bootstrap replicated." if full else ""))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", nargs="+", type=Path)
    p.add_argument("--bootstrap", action="store_true", help="also regenerate all 4,000 bootstrap resamples")
    args = p.parse_args()
    for path in args.directory:
        audit(path, args.bootstrap)
