"""Independent check of Mender's main experiment. Python standard library only.

Run python3 tests/independent.py from the repository root. No imports from
Mender, no simulator executable, no saved traces and no writes. The default
replays the first seed in every main case from the recorded parameters. The
normal intervals below are an independent numerical cross-check only.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics

ROOT = Path(__file__).resolve().parents[1]
LAYOUTS = {"bare": 0, "random": 0, "strata": 0, "hedge": .375,
           "focus": .75, "focus_strata": .75}
HEAD = "case seed policy first damaged spent spent_half erased nominal overlap".split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def random_stream(seed):
    """Forward generation of the MT19937-64 sequence used by the C++ standard."""
    mask = 2**64 - 1
    values = [seed]
    for i in range(1, 312):
        a = values[-1]
        values.append((6364136223846793005 * (a ^ (a >> 62)) + i) & mask)
    while True:
        for i in range(312):
            y = (values[i] & 0xFFFFFFFF80000000) | (values[(i+1) % 312] & 0x7FFFFFFF)
            v = values[(i+156) % 312] ^ (y >> 1)
            if y % 2:
                v ^= 0xB5026F5AA96619E9
            values[i] = v
            v ^= (v >> 29) & 0x5555555555555555
            v ^= (v << 17) & 0x71D67FFFEDA60000
            v ^= (v << 37) & 0xFFF7EEE000000000
            v ^= v >> 43
            yield (v >> 11) / 2**53


def centres(p, policy, seed):
    if policy == "bare":
        return []
    count, band, q = p["budget"], p["band"], LAYOUTS[policy]
    rows = max(d for d in range(1, math.isqrt(count // 2)+1) if count % d == 0)
    cols = count // rows
    inside = q + (1-q) * band / 2
    rng = random_stream(2*seed+1)
    points = []
    for j in range(count):
        u, y = next(rng), next(rng)
        if policy.endswith("strata"):
            u, y = (j % cols + u) / cols, (j // cols + y) / rows
        # Inverse sampling by distance from the centre, using a symmetric CDF.
        t = abs(2*u-1)
        d = band/2 * t/inside if t <= inside else 1 - (1-t)/(1-q)
        points.append((1 + math.copysign(d, u-.5), y))
    return points


def scratches(p, seed):
    rng = random_stream(2*seed)
    for t in range(1, p["horizon"]+1):
        span = p["band"] if next(rng) < p["bias"] else 2
        cx, cy = 1 + (next(rng)-.5)*span, next(rng)
        if t > p["switch_after"]:
            cx = (cx+p["shift"]) % 2
        theta = math.pi * next(rng)
        c, s = math.cos(theta), math.sin(theta)

        def hit(x, y):
            # Rotate to scratch coordinates and measure distance beyond the ends.
            dx, dy = math.remainder(x-cx, 2), y-cy
            extra = max(0, abs(c*dx + s*dy) - p["length"]/2)
            return extra**2 + (c*dy-s*dx)**2 <= p["halfwidth"]**2

        yield hit


def crosses(bits, n):
    """Converge bitwise dilation from the top rim on a horizontally periodic grid."""
    w = 2*n
    top = (1 << w)-1
    bottom = top << (w*(n-1))
    left = ((1 << (w*n))-1) // top
    right = left << (w-1)
    reach = bits & top
    while not reach & bottom:
        east = ((reach & ~right) << 1) | ((reach & right) >> (w-1))
        west = ((reach & ~left) >> 1) | ((reach & left) << (w-1))
        grow = bits & (reach | east | west | (reach << w) | (reach >> w))
        if grow == reach:
            return False
        reach = grow
    return True


def replay(p, seed):
    """Dense masks and set unions, independent of the kernel's bounding boxes."""
    n, h = p["n"], p["horizon"]
    xs = [(i+.5)/n for i in range(2*n)]
    ys = xs[:n]
    masks, active = {}, {}
    for name in LAYOUTS:
        active[name] = centres(p, name, seed)
        masks[name] = [0, h+1, 0, 0, 0, 0, 0]
    for t, hit in enumerate(scratches(p, seed), 1):
        cut = sum(1 << (r*2*n+c) for r, y in enumerate(ys)
                  for c, x in enumerate(xs) if hit(x, y))
        for name, points in active.items():
            bits, first, spent, mid, erased, nominal, overlap = masks[name]
            bits |= cut
            union = 0
            remaining = []
            for x, y in points:
                if not hit(x, y):
                    remaining.append((x, y))
                    continue
                spent += 1
                xx = [math.remainder(a-x, 2)**2 for a in xs]
                yy = [(b-y)**2 for b in ys]
                patch = sum(1 << (i*2*n+j) for i, dy in enumerate(yy)
                            for j, dx in enumerate(xx) if dy+dx <= p["radius"]**2)
                nominal += patch.bit_count()
                overlap += (patch & union).bit_count()
                union |= patch
            active[name] = remaining
            erased += (bits & union).bit_count()
            bits &= ~union
            if t == h // 2:
                mid = spent
            if first > h and crosses(bits, n):
                first = t
            masks[name] = [bits, first, spent, mid, erased, nominal, overlap]
    return {k: (v[1], v[0].bit_count(), *v[2:]) for k, v in masks.items()}


def estimate(values):
    """Mean with approximate 95% normal interval for paired seed differences."""
    mean = statistics.fmean(values)
    margin = statistics.NormalDist().inv_cdf(.975)*statistics.stdev(values)/math.sqrt(len(values))
    return [round(x, 6) for x in (mean, mean-margin, mean+margin)]


def read_ledgers(folder):
    plan = json.loads((folder / "plan.json").read_text())
    receipt = json.loads((folder / "receipt.json").read_text())
    cfg = plan["config"]
    p = cfg["base"]
    h, n, count = p["horizon"], p["n"], cfg["pairs"]
    seeds = range(cfg["seed"], cfg["seed"]+count)
    cases = {k: dict(p, **v) for k, v in cfg["cases"].items()}
    require(digest(folder / "trials.csv") == receipt["sha256"] and
            digest(folder / "plan.json") == receipt["plan_sha256"], "ledger or plan checksum")
    for src in ("model.hpp", "kernel.cpp", "runner.py"):
        require(digest(ROOT / "mender" / src) == plan["source_sha256"][src], src)
    require(cfg == json.loads((ROOT / "configs/main.json").read_text()), "main configuration")
    require(set(cases) == {"edge", "uniform", "opposite", "switch"} and
            list(LAYOUTS) == plan["policies"], "main cases and policies")
    require(p["neighbours"] == 4 and p["lag"] == p["shift"] == p["switch_after"] == 0 and
            cases["edge"] == p and cases["uniform"] == dict(p, bias=0) and
            cases["opposite"] == dict(p, shift=1) and
            cases["switch"] == dict(p, shift=1, switch_after=h//2), "paired design")
    for label in ("pilot", "smoke", "sweep", "sensitivity", "move"):
        other = json.loads((ROOT / "configs" / (label + ".json")).read_text())
        require(seeds.stop <= other["seed"] or other["seed"]+other["pairs"] <= seeds.start,
                f"seed overlap with {label}")
    max_disk = (math.floor(2*p["radius"]*n)+1)**2
    data = {case: {policy: {} for policy in LAYOUTS} for case in cases}
    with (folder / "trials.csv").open(newline="") as f:
        reader = csv.reader(f)
        require(next(reader) == HEAD, "ledger header")
        for row in reader:
            require(len(row) == len(HEAD), "wrong column count")
            case, seed, policy = row[0], int(row[1]), row[2]
            group = data[case][policy]
            require(seed in seeds and seed not in group, f"bad pair {row[:3]}")
            vals = tuple(map(int, row[3:]))
            first, area, spent, mid, erased, nominal, overlap = vals
            require(1 <= first <= h+1 and 0 <= area <= 2*n*n and
                    0 <= mid <= spent <= (0 if policy == "bare" else p["budget"]) and
                    0 <= overlap <= nominal <= max_disk*spent and
                    0 <= erased <= nominal-overlap, f"bad accounting {row}")
            group[seed] = vals
    require(receipt["rows"] == len(cases)*len(LAYOUTS)*count, "wrong row count")
    for case, policies in data.items():
        for name, group in policies.items():
            require(len(group) == count, f"incomplete group {case}/{name}")
            for seed, vals in group.items():
                first, area, spent, mid, erased, nominal, overlap = vals
                bare = policies["bare"][seed]
                require(bare[0] <= first and 0 <= bare[1]-area <= erased,
                        f"repair exceeds control {case}/{name}/{seed}")
                if not spent:
                    require(vals == bare, "zero spend changed the outcome")
                if case == "switch":
                    before = data["edge"][name][seed]
                    require(mid == before[3] and min(first, h//2+1) == min(before[0], h//2+1),
                            f"midpoint consistency {name}/{seed}")
    require(data["edge"]["bare"] == data["opposite"]["bare"], "translation invariance")
    return data, cases, seeds, receipt


def summarize(data, seeds, h):
    result = {}
    gains = {}
    for case, policies in data.items():
        result[case] = {}
        for name, group in policies.items():
            scores = [group[s][0]-1 for s in seeds]
            ref = [policies["random"][s][0]-1 for s in seeds]
            diff = [x-y for x, y in zip(scores, ref)]
            won = sum(x == h and y < h for x, y in zip(scores, ref))
            lost = sum(x < h and y == h for x, y in zip(scores, ref))
            paired = [100*((x == h)-(y == h)) for x, y in zip(scores, ref)]
            result[case][name] = dict(mean_intact=statistics.fmean(scores),
                                      survivors=scores.count(h), wins=won, losses=lost,
                                      delta_events=estimate(diff), delta_pp=estimate(paired),
                                      mean_spent=statistics.fmean(v[2] for v in group.values()))
            if name == "focus":
                gains[case] = diff
    result["edge_minus_opposite_focus_gain_events"] = estimate(
        [x-y for x, y in zip(gains["edge"], gains["opposite"])])
    return result


def compare_tables(folder, report, data, seeds, h):
    """Independently check published outputs if the analysis has been run."""
    if not (folder / "summary.csv").exists():
        return {"status": "simulation only"}
    n = len(seeds)
    expected = {(case, policy) for case in data for policy in LAYOUTS}
    with (folder / "summary.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            case, policy = row["case"], row["policy"]
            expected.remove((case, policy))
            entry = report[case][policy]
            require(int(row["survivors"]) == entry["survivors"] and
                    abs(float(row["mean_free"])-entry["mean_intact"]) < 1e-7 and
                    abs(float(row["survival"])-entry["survivors"]/n) < 1e-8 and
                    abs(float(row["spent"])-entry["mean_spent"]) < 1e-7, "summary mismatch")
    require(not expected, "incomplete summary")
    keys = {(case, policy) for case in data for policy in LAYOUTS if policy != "random"}
    count = len(keys)
    with (folder / "contrasts.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            if row["comparator"] != "random":
                continue
            case, policy = row["case"], row["policy"]
            keys.remove((case, policy))
            entry = report[case][policy]
            target = entry["delta_events"] + entry["delta_pp"] + [entry["wins"], entry["losses"]]
            fields = ("delta_free", "low", "high", "delta_survival_pp", "survival_low",
                      "survival_high", "only_policy_survives", "only_comparator_survives")
            require(all(abs(float(row[k])-val) < 1e-6 for k, val in zip(fields, target)),
                    f"paired contrast mismatch for {case}/{policy}")
            if policy == "focus" and case != "switch":
                scores = [data[case][policy][s][0]-data[case]["random"][s][0] for s in seeds]
                z = statistics.NormalDist().inv_cdf(1 - .05/(2*3))
                margin = z*statistics.stdev(scores)/math.sqrt(n)
                require(abs(float(row["family_low"])+margin-statistics.fmean(scores)) < 1e-7
                        and abs(float(row["family_high"])-margin-statistics.fmean(scores)) < 1e-7,
                        f"family contrast mismatch for {case}")
    require(not keys, "missing contrasts")
    expected = {(case, name, t) for case in data for name in LAYOUTS for t in range(h+1)}
    ncurve = len(expected)
    with (folder / "curves.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            case, name, t = row["case"], row["policy"], int(row["event"])
            expected.remove((case, name, t))
            alive = sum(v[0] > t for v in data[case][name].values())
            require(alive == int(row["count"]) and abs(float(row["survival"])-alive/n) < 1e-8,
                    f"curve mismatch for {case}/{name}/{t}")
    require(not expected, "incomplete survival curves")
    return {"summaries": len(data)*len(LAYOUTS), "paired_contrasts": count,
            "family_intervals": 3, "survival_curve_points": ncurve}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=ROOT / "results/main")
    parser.add_argument("--replay", type=int, default=1,
                        help="first N held-out seeds to regenerate in every case (0 skips)")
    args = parser.parse_args()
    data, cases, seeds, receipt = read_ledgers(args.folder)
    require(0 <= args.replay <= len(seeds), "invalid replay count")
    for case, params in cases.items():
        for seed in seeds[:args.replay]:
            recomputed = replay(params, seed)
            for policy, vals in recomputed.items():
                observed = data[case][policy][seed]
                require(vals == observed, f"{case}/{seed}/{policy}: {vals} != {observed}")
    report = dict(verified_rows=receipt["rows"], sha256=receipt["sha256"],
                  translated_bare_pairs=len(seeds), matched_midpoints=len(seeds)*len(LAYOUTS),
                  replayed_rows=args.replay*len(cases)*len(LAYOUTS),
                  interval="estimate, lower, upper. Pointwise 95% normal paired intervals",
                  comparisons_vs_random=summarize(data, seeds, cases["edge"]["horizon"]))
    report["checked_tables"] = compare_tables(args.folder, report["comparisons_vs_random"],
                                              data, seeds, cases["edge"]["horizon"])
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
