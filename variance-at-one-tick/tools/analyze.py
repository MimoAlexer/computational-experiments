#!/usr/bin/env python3
"""Build derived CSVs from a Rust run. Standard library, Python 3.9+.

Use integers to subtract the exact reference *before* rounding any error
to a reporting float. A blank relative error has no defined denominator.
"""
import argparse
import csv
import math
import struct
from collections import Counter, defaultdict
from contextlib import contextmanager
from fractions import Fraction
from pathlib import Path
from statistics import median

CASE = "suite dist n p scale base_q".split()
KEY = "id order method chunk tree".split()
SERIAL = ("raw", "two_pass", "corrected", "welford", "shifted")
MERGED = ("chan", "chan_shift")
TREES = ("left", "right", "balanced")
STATUSES = ("positive", "negative", "false_zero", "true_zero", "false_positive", "nonfinite")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read_csv(path):
    with path.open(newline="", encoding="utf8") as f:
        yield from csv.DictReader(f)


@contextmanager
def writer(path, fields):
    with path.open("x", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields.split())
        yield w.writerow


def bits(value):
    return struct.pack(">d", value).hex()


def from_bits(value):
    return struct.unpack(">d", bytes.fromhex(value))[0]


def quantile(xs, q):
    if not xs:
        return None
    return sorted(xs)[max(0, math.ceil(len(xs) * q) - 1)]


def med(xs):
    return median(xs) if xs else None


def maximum(xs):
    return max(xs, default=None)


def params(c):
    return tuple(c[k] for k in CASE)


def scale(c):
    # A numerator D in ticks maps to the real variance D*a/b.
    e = 2 * int(c["scale"]) - 20
    return 1 << max(0, e), int(c["n"]) ** 2 << max(0, -e)


def status(v, zero):
    if not math.isfinite(v):
        return "nonfinite"
    if v < 0:
        return "negative"
    if v == 0:
        return "true_zero" if zero else "false_zero"
    return "false_positive" if zero else "positive"


def expected(c):
    for order in c["orders"].split("|"):
        for method in SERIAL:
            yield order, method, "0", "none"
        for chunk in c["chunks"].split("|"):
            for method in MERGED:
                for tree in TREES:
                    yield order, method, chunk, tree


def inputs(cases, dest):
    groups = defaultdict(list)
    with writer(dest / "input_errors.csv",
                "id latent_var stored_var stored_minus_latent input_relative changed_fraction") as emit:
        for cid, c in cases.items():
            latent, stored = int(c["latent_num"]), int(c["stored_num"])
            a, b = scale(c)
            rel = (stored - latent) / latent if latent else None
            frac = int(c["changed"]) / int(c["n"])
            emit([cid, latent*a / b, stored*a / b, (stored - latent)*a / b, rel, frac])
            groups[params(c)].append((rel, frac, stored == 0))
    with writer(dest / "input_summary.csv", " ".join(CASE) +
                " seeds zero_truth changed_median input_signed_median input_abs_median input_abs_max") as emit:
        for key, rows in groups.items():
            rel = [r for r, _, _ in rows if r is not None]
            abs_rel = [abs(r) for r in rel]
            emit([*key, len(rows), sum(z for _, _, z in rows),
                  med([v for _, v, _ in rows]), med(rel), med(abs_rel), maximum(abs_rel)])


def process(data, cases, dest):
    groups = defaultdict(list)
    counts = defaultdict(Counter)
    forest = defaultdict(dict)
    missing = {key: set(expected(c)) for key, c in cases.items()}
    fields = " ".join(KEY) + " estimate_minus_stored stored_minus_latent estimate_minus_latent relative abs_relative over_1pct exact"
    with writer(dest / "errors.csv", fields) as emit:
        for r in read_csv(data / "estimates.csv"):
            key = tuple(r[k] for k in KEY)
            cid, order, method, chunk, tree = key
            c = cases[cid]
            check(key[1:] in missing[cid], f"duplicate or unexpected result {key}")
            missing[cid].remove(key[1:])
            v = from_bits(r["bits"])
            check(bits(float(r["estimate"])) == r["bits"], f"decimal mismatch {key}")
            a, b = scale(c)
            L, D = int(c["latent_num"]), int(c["stored_num"])
            truth_zero = D == 0
            above = math.isfinite(v) and v > float(c["range_bound"])
            st = status(v, truth_zero)
            check((st, int(above)) == (r["status"], int(r["above_bound"])), f"flags {key}")
            delta_input = (D-L)*a / b
            if math.isfinite(v):
                x, y = v.as_integer_ratio()
                num, den = x*b - y*D*a, y*b
                est_error = num / den
                total = (x*b - y*L*a) / den
                exact = int(num == 0)
                abs_est = abs(est_error)
                if D:
                    rel = num / (y*D*a)
                    arel = abs(rel)
                    over = int(100*abs(num) > y*D*a)
                else:
                    rel = arel = over = None
            else:
                est_error = total = rel = arel = over = exact = abs_est = None
            emit([*key, est_error, delta_input, total, rel, arel, over, exact])
            groups[params(c) + key[1:]].append((arel, abs_est, over, exact, st, above))
            for tag in (("all", "all"), ("all", method), (c["suite"], "all"), (c["suite"], method)):
                ct = counts[tag]
                ct[st] += 1
                ct["zero_truth"] += truth_zero
                ct["above_bound"] += above
                ct["rows"] += 1
                ct["over_1pct"] += over or 0
                ct["exact"] += exact or 0
            if method in MERGED:
                forest[key[:-1]][tree] = (r["bits"], v)
    check(not any(missing.values()), "incomplete case / order / tree grid")

    fields = " ".join(CASE) + " order method chunk tree seeds defined exact over_1pct above_bound " + " ".join(STATUSES)
    with writer(dest / "summary.csv", fields + " median_abs_rel p90_abs_rel max_abs_rel max_abs_error") as emit:
        for key, rows in groups.items():
            valid = [row[0] for row in rows if row[0] is not None]
            abserr = [row[1] for row in rows if row[1] is not None]
            signs = Counter(row[4] for row in rows)
            emit([*key, len(rows), len(valid), sum(row[3] or 0 for row in rows),
                  sum(row[2] or 0 for row in rows), sum(row[5] for row in rows),
                  *(signs[s] for s in STATUSES), med(valid), quantile(valid, .9),
                  maximum(valid), maximum(abserr)])
    cols = ("rows", "zero_truth") + STATUSES + ("above_bound", "over_1pct", "exact")
    with writer(dest / "status_counts.csv", "suite method " + " ".join(cols)) as emit:
        for key in sorted(counts):
            emit([*key, *(counts[key][s] for s in cols)])
    return forest


def paired_trees(cases, forest, dest):
    groups = defaultdict(list)
    fields = "id order method chunk distinct_bits span relative_span over_1pct closest"
    with writer(dest / "trees.csv", fields) as emit:
        for key, trees in forest.items():
            c = cases[key[0]]
            check(set(trees) == set(TREES), f"unpaired trees {key}")
            a, b = scale(c)
            truth = Fraction(int(c["stored_num"]) * a, b)
            distinct = len({pair[0] for pair in trees.values()})
            if all(math.isfinite(v) for _, v in trees.values()):
                values = {tree: Fraction(v) for tree, (_, v) in trees.items()}
                span = max(values.values()) - min(values.values())
                rel = float(span / truth) if truth else None
                over = int(span * 100 > truth) if truth else None
                errors = {t: abs(v - truth) for t, v in values.items()}
                best = min(errors.values())
                closest = "|".join(t for t in TREES if errors[t] == best)
                span = float(span)
            else:
                span = rel = over = closest = None
            emit([*key, distinct, span, rel, over, closest])
            groups[params(c) + key[1:]].append((distinct, rel, over, closest))
    fields = " ".join(CASE) + " order method chunk seeds defined different_bits over_1pct median_span_rel max_span_rel left_wins right_wins balanced_wins tied"
    with writer(dest / "tree_summary.csv", fields) as emit:
        for key, rows in groups.items():
            valid = [r[1] for r in rows if r[1] is not None]
            wins = Counter(r[3] for r in rows if r[3])
            emit([*key, len(rows), len(valid), sum(r[0] > 1 for r in rows),
                  sum(r[2] or 0 for r in rows), med(valid), maximum(valid),
                  *(wins[t] for t in TREES), sum(count for t, count in wins.items() if "|" in t)])


def benchmark(src, dest, data):
    grouped = defaultdict(list)
    pos = defaultdict(Counter)
    answers = defaultdict(set)
    for r in read_csv(src):
        name = r["method"]
        check(int(r["elapsed_ns"]) > 0, "invalid batch duration")
        check((r["n"], r["repetitions"]) == ("65536", "128"), "batch size changed")
        check(int(r["chunk"]) == (64 if name in MERGED else 0), "unexpected chunk")
        group = int(r["round"])
        j = int(r["position"])
        check(0 <= group < 21 and 0 <= j < 7, "invalid round")
        check(name == (SERIAL + MERGED)[(j + 3 * group) % 7], "rotation mismatch")
        grouped[name].append(int(r["elapsed_ns"]) / (int(r["n"]) * int(r["repetitions"])))
        pos[name][j] += 1
        answers[name].add(r["answer_bits"])
    check(set(grouped) == set(SERIAL + MERGED), "incomplete benchmark")
    # The benchmark workload is also an accuracy case. Validate its answers.
    ref = [c["id"] for c in read_csv(data / "cases.csv") if c["suite"] == "prefix"
           and c["n"] == "65536" and c["seed"] == "10001" and c["p"] == "38"]
    check(len(ref) == 1, "missing timing reference")
    seen = set()
    for r in read_csv(data / "estimates.csv"):
        if r["id"] == ref[0] and r["order"] == "given" and (
                r["tree"] == "none" or (r["tree"] == "balanced" and r["chunk"] == "64")):
            check(answers[r["method"]] == {r["bits"]}, "timing result mismatch")
            seen.add(r["method"])
    check(seen == set(grouped), "timing output reference incomplete")
    passed = True
    with writer(dest / "timing_quality.csv", "method batches p90_over_p10 relative_mad pass") as emit:
        for name, xs in grouped.items():
            check(pos[name] == Counter({j: 3 for j in range(7)}), "unbalanced rotation")
            mid = median(xs)
            mad = median(abs(x-mid) for x in xs) / mid
            ratio = quantile(xs, .9) / quantile(xs, .1)
            ok = ratio <= 1.20 and mad <= .05
            passed = passed and ok
            emit([name, len(xs), ratio, mad, int(ok)])
    print("Timing dispersion gate:", "PASS" if passed else "FAIL. Withhold speed comparisons.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--timing", type=Path)
    args = parser.parse_args()
    cases = {}
    for c in read_csv(args.data / "cases.csv"):
        check(c["id"] not in cases, "duplicate case")
        cases[c["id"]] = c
    check(cases, "no cases")
    args.out.mkdir(parents=True, exist_ok=False)
    inputs(cases, args.out)
    forest = process(args.data, cases, args.out)
    paired_trees(cases, forest, args.out)
    print(f"Derived exact-first errors for {len(cases)} cases and {len(forest)} matched triples.")
    if args.timing:
        benchmark(args.timing, args.out, args.data)


if __name__ == "__main__":
    main()
