#!/usr/bin/env python3
"""Check archived streams, error decomposition, comparisons and identities.

Independent of the arithmetic in analyze.py. Requires Python 3.9+ only.
"""
import argparse
import csv
import math
import struct
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

from independent_check import Case, bits, require, ticks, round_integer


def read(path):
    with path.open(newline="", encoding="utf8") as file:
        yield from csv.DictReader(file)


def f64(x):
    return struct.unpack(">d", bytes.fromhex(x))[0]


def case(c):
    return Case(int(c["id"]), c["suite"], c["dist"], int(c["seed"]), int(c["n"]),
                int(c["p"]), int(c["scale"]), int(c["base_q"]))


def check_streams(data, cases):
    streams = defaultdict(list)
    specs = {}
    for r in read(data / "streams.csv"):
        k = r["stream"]
        seq = streams[k]
        desc = r["dist"], int(r["seed"]), int(r["n"])
        require(specs.setdefault(k, desc) == desc, f"stream metadata mismatch {k}")
        require(len(seq) == int(r["start"]), f"stream offset mismatch {k}")
        seq.extend(map(int, r["ticks"].split()))
    for k, seq in streams.items():
        d, seed, n = specs[k]
        require(tuple(seq) == ticks(d, seed, n), f"cannot regenerate stream {k}")
    require(set(streams) == {c["stream"] for c in cases.values()}, "stream id mismatch")
    total = 0
    for r in cases.values():
        c = case(r)
        u = streams[r["stream"]][:c.n]
        require(tuple(u) == ticks(c.dist, c.seed, c.n), f"case {c.id} prefix mismatch")
        obs = [round_integer(c.anchor + t) - c.anchor for t in u]
        lo, hi = min(obs), max(obs)
        require((lo, hi) == (int(r["min_tick"]), int(r["max_tick"])),
                f"case {c.id} min or max mismatch")
        bound = math.ldexp((hi - lo)**2, 2*c.scale - 22)
        require(bound == float(r["range_bound"]), f"case {c.id} bound mismatch")
        if data.joinpath("inputs.csv").exists():
            given = list(read(data / "inputs.csv"))
            require(len(given) == c.n, "input file length mismatch")
            for i, (t, z, row) in enumerate(zip(u, obs, given)):
                expected = math.ldexp(c.anchor + z, c.scale - 10)
                require((i, t, z) == tuple(int(row[k]) for k in
                        ("index", "latent_tick", "stored_tick")), "input ticks mismatch")
                require(bits(expected) == row["bits"] == bits(float(row["value"])),
                        "input decimal mismatch")
        total += c.n
    print(f"{len(streams)} streams reconstructed. {total:,} sample positions checked against archived prefixes.")


def truth(c):
    factor = F(2) ** (2*int(c["scale"]) - 20) / int(c["n"])**2
    return tuple(int(c[k]) * factor for k in ("latent_num", "stored_num"))


def check_errors(data, derived, cases):
    refs = {cid: truth(c) for cid, c in cases.items()}
    raw = read(data / "estimates.csv")
    err = read(derived / "errors.csv")
    flags = Counter()
    grouped = defaultdict(dict)
    workers = {}
    scaled = {}
    scaled_cases = 0
    count = 0
    keynames = ("id", "order", "method", "chunk", "tree")
    for r, measurement in zip(raw, err):
        count += 1
        key = tuple(r[k] for k in keynames)
        require(key == tuple(measurement[k] for k in keynames), f"key mismatch {key}")
        cid, order, method, chunk, tree = key
        c = cases[cid]
        latent, stored = refs[cid]
        val = f64(r["bits"])
        require(math.isfinite(val), f"nonfinite result observed {key}")
        v = F.from_float(val)
        est = v - stored
        change = stored - latent
        total = v - latent
        require(est + change == total, "signed decomposition failed")
        for field, exact in [("estimate_minus_stored", est), ("stored_minus_latent", change),
                             ("estimate_minus_latent", total)]:
            require(float(measurement[field]) == float(exact), f"{field} mismatch {key}")
        require(int(measurement["exact"]) == (est == 0), f"exactness mismatch {key}")
        if stored:
            ratio = est / stored
            require(float(measurement["relative"]) == float(ratio), f"relative error mismatch {key}")
            require(float(measurement["abs_relative"]) == float(abs(ratio)), f"abs error mismatch {key}")
            require(int(measurement["over_1pct"]) == (abs(ratio) > F(1,100)), f"1% flag {key}")
        else:
            for field in ("relative", "abs_relative", "over_1pct"):
                require(measurement[field] == "", f"constant input ratio {key}")
        if tree != "none":
            grouped[key[:-1]][tree] = r["bits"]
            if c["suite"] in ("map", "cross", "rare"):
                refkey = tuple(c[k] for k in ("dist", "seed", "n", "p", "scale", "base_q")) + key[1:]
                workers[refkey] = r["bits"]
        if c["p"] == "38" and c["suite"] in ("map", "rescale"):
            skey = (c["seed"],) + key[1:]
            if c["suite"] == "map":
                scaled[skey] = v
            else:
                require(v == scaled[skey] * F(2) ** (2 * int(c["scale"])), f"rescale mismatch {key}")
                scaled_cases += 1
        flags[r["status"]] += 1
    require(next(raw, None) is None and next(err, None) is None, "unequal table lengths")
    require(count == sum(len(c["orders"].split("|")) * (5+6*len(c["chunks"].split("|")))
                         for c in cases.values()), "incomplete estimates")
    triples = len(grouped)
    for row in read(derived / "trees.csv"):
        key = tuple(row[k] for k in keynames[:-1])
        group = grouped.pop(key)
        require(sorted(group) == ["balanced","left","right"], f"missing tree {key}")
        require(int(row["distinct_bits"]) == len(set(group.values())), f"bit count {key}")
        vals = [F(f64(v)) for v in group.values()]
        delta = max(vals) - min(vals)
        require(float(row["span"]) == float(delta), f"tree span mismatch {key}")
        stored = refs[key[0]][1]
        if stored:
            require(float(row["relative_span"]) == float(delta/stored), f"relative span {key}")
            require(int(row["over_1pct"]) == (delta*100 > stored), f"1% span {key}")
        else:
            require(row["relative_span"] == row["over_1pct"] == "", "constant tree span")
    require(not grouped, "missing matched triples")
    print(f"{count:,} signed error decompositions and {triples:,} matched tree triples verified.")
    print(f"Result classifications: {dict(sorted(flags.items()))}")
    if (data / "threads.csv").exists():
        seen = set()
        for r in read(data / "threads.csv"):
            key = tuple(r[k] for k in ("dist", "seed", "n", "p", "scale", "base_q", "order"))
            key += ("chan_shift" if r["shifted"] == "1" else "chan", r["chunk"], r["tree"])
            require(workers[key] == r["variance_bits"], f"worker mismatch {key}")
            seen.add((key, r["workers"]))
        require(len(seen) == 432 and scaled_cases == 928, "missing schedule or rescaling checks")
        print(f"{len(seen)} threaded variance matches. {scaled_cases} exact power-of-two rescalings.")


def check_patterns(data):
    count = violations = 0
    base = 1 << 52
    path = data / "patterns.csv"
    if not path.is_file():
        return
    it = read(path)
    for n in (2, 4, 8, 16):
        for s in (0, 1):
            for mask in range(1 << n):
                r = next(it)
                require((n, s, mask) == tuple(int(r[k]) for k in ("n", "translation", "mask")),
                        "pattern table incomplete or in wrong order")
                odd_mask = mask ^ (((1 << n) - 1) if s else 0)
                o = bin(odd_mask).count("1")
                second = bin(odd_mask & 0xaaaa).count("1")
                require((o, second) == (int(r["odd"]), int(r["odd_second"])), "odd count")
                truth = o * (n-o) / (n*n)
                single = o / (2*n) if truth else 0.
                pair = second / n if truth else 0.
                mean = base + (2*s if truth else (1 if o else 2*s))
                require((mean, single, pair, truth) == tuple(f64(r[k]) for k in
                        ("mean_bits", "single_bits", "pair_bits", "shared_bits")), "parity failure")
                violations += single > .25
                count += 1
    require(next(it, None) is None and count == 131624 and violations == 52856, "enumeration total")
    print(f"{count:,} patterns checked. {violations:,} singleton range-bound violations.")


def check_gaps(data):
    path = data / "gaps.csv"
    if not path.is_file():
        return
    seen = set()
    for r in read(path):
        n, b, orientation, gap = (int(r[k]) for k in ("n", "majority_tick", "direction", "gap"))
        require(n in {1 << k for k in range(1,17)} and b in {2048,2049} and
                orientation in {-1,1} and gap in {1 << k for k in range(11)}, "gap design")
        seen.add((n,b,orientation,gap))
        # Recompute the complete exceptional path with integers. The other
        # subtree always has mean b, so no other correction contributes.
        size, delta, twice_m2 = 1, orientation * gap, 0
        while size < n:
            twice_m2 += size * delta * delta
            center = F(2*b + delta, 2)
            delta = round(center) - b
            size *= 2
        require(f64(r["measured_bits"]) == twice_m2 / (2*n), "gap prediction")
        require(float(r["predicted_m2"]) == twice_m2 / 2, "gap closed form")
        require(int(r["true_num"]) == (n-1)*gap*gap, "gap numerator")
        require(f64(r["shared_bits"]) == (n-1)*gap*gap / (n*n), "gap origin")
    require(len(seen) == 704, "gap coverage")
    print(f"{len(seen)} wider-gap cases verified by integer path recurrence.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("derived", type=Path)
    args = p.parse_args()
    cases = {r["id"]:r for r in read(args.data / "cases.csv")}
    require(cases, "empty study")
    check_streams(args.data, cases)
    check_errors(args.data, args.derived, cases)
    check_patterns(args.data)
    check_gaps(args.data)


if __name__ == "__main__":
    main()
