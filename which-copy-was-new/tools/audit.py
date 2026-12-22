#!/usr/bin/env python3
"""Read-only audit of exported CSV data with independent bit-parallel LCS.

Python 3.10+ standard library. Run from anywhere. No Rust installation needed.
"""
import argparse
import csv
import hashlib
import itertools
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
METHODS = ("myers", "patience", "context")
FAMILIES = ("unique", "iid2", "iid4", "iid16", "iid64", "ribbons", "echoes")
CORE = ("delete", "adjacent", "flat", "edge", "fresh", "two", "swap", "retype")
CONTROL = ("delete", "insert", "fresh", "two_fresh")


def verify_hashes(name):
    for line in (ROOT / "notes" / (name + ".sha256")).read_text().splitlines():
        want, path = line.split("  ", 1)
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == want, path


def table(path):
    with path.open(newline="", encoding="ascii") as f:
        for row in csv.DictReader(f):
            assert None not in row and None not in row.values(), (path, row)
            yield row


def positions(s):
    return [] if s == "." else list(map(int, s.split()))


def contours(a, b):
    """Bit j flags where the LCS length increments when including b[j]."""
    masks = defaultdict(int)
    for j, letter in enumerate(b):
        masks[letter] |= 1 << j
    rows = [0]
    for letter in a:
        s = rows[-1]
        matches = masks[letter] | s
        rows.append(matches & ~(matches - ((s << 1) | 1)))
    return rows


def inspect(a, b):
    forward = contours(a, b)
    reverse = contours(a[::-1], b[::-1])
    n, m = len(a), len(b)
    length = forward[-1].bit_count()
    assert length == reverse[-1].bit_count()
    possible_old, possible_new, edges = set(), set(), 0
    for i, x in enumerate(a):
        # Any optimal match uses at most n-L old skips and m-L new skips.
        for j in range(max(0, i - (n - length)), min(m, i + (m - length) + 1)):
            if x != b[j]:
                continue
            before = (forward[i] & ((1 << j) - 1)).bit_count()
            after = (reverse[n - 1 - i] & ((1 << (m - 1 - j)) - 1)).bit_count()
            if before + 1 + after == length:
                possible_old.add(i)
                possible_new.add(j)
                edges += 1
    return (n + m - 2 * length, edges, int(edges == length),
            sorted(set(range(n)) - possible_old), sorted(set(range(m)) - possible_new))


def replay(a, b, row):
    i, j, hunks = 0, 0, 0
    old, new, out = [], [], []
    prev = "M"
    for op in row["tape"]:
        hunks += op != "M" and prev == "M"
        if op == "M":
            out.append(a[i])
            i += 1
            j += 1
        elif op == "I":
            new.append(j)
            out.append(b[j])  # serialized insert payload comes from the target field
            j += 1
        else:
            assert op == "D"
            old.append(i)
            i += 1
        prev = op
    assert i == len(a) and j == len(b) and "".join(out) == b
    assert positions(row["old"]) == old and positions(row["new"]) == new
    assert len(old) + len(new) == int(row["cost"]) and hunks == int(row["hunks"])
    return old, new


def near(s, v):
    if v is None:
        assert s == ".", (s, v)
    else:
        assert abs(float(s) - v) < 1e-9, (s, v)


def widths(a):
    return [len(list(group)) for key, group in itertools.groupby(a)]


def expected(f, arm, w, context):
    if f == "unique":
        return 1.0
    n = sum(w)
    if arm == "delete":
        return len(w) / n
    # Sum over runs using the probability of selecting a particular run.
    if arm == "adjacent":
        return sum((r/n) * (1/r if context and r > 1 else 0.5/r) for r in w)
    if arm == "flat":
        return sum(r/n/(r+1) for r in w)
    if arm == "edge":
        return sum((r/n) * (0.0 if context and r > 1 else 0.5) for r in w)
    return None


def fresh_ties(a, b, pos):
    """Exhaustively rescore all shortest localizations of a fresh substitution."""
    x, y = "<" + a + ">", "<" + b + ">"
    scores = {}
    for deleted in range(len(a)):
        if a[:deleted] + a[deleted+1:] != b[:pos] + b[pos+1:]:
            continue
        keep_a = [i for i in range(len(a)) if i != deleted]
        keep_b = [j for j in range(len(b)) if j != pos]
        scores[deleted] = sum((x[i] == y[j]) + (x[i+2] == y[j+2])
                              for i, j in zip(keep_a, keep_b))
    top = max(scores.values())
    winners = [i for i, score in scores.items() if score == top]
    assert pos in winners
    return ("unique" if len(scores) == 1 else
            "resolved" if len(winners) == 1 else "residual", max(winners) != pos)


def key(row):
    return row["family"], int(row["rep"]), row["arm"]


def check(data):
    totals, extras, tie_stats = Counter(), Counter(), Counter()
    supplement = iter(table(data / "exploratory/patches.csv"))
    for stage, families in (("main", FAMILIES[:5]), ("holdout", FAMILIES[5:])):
        path = data / stage
        docs = iter(table(path / "documents.csv"))
        histories = iter(table(path / "histories.csv"))
        tapes = iter(table(path / "patches.csv"))
        stats, strata, contrasts = defaultdict(Counter), defaultdict(Counter), defaultdict(list)
        for f in families:
            arms = CONTROL if f == "unique" else CORE
            for rep in range(1024):
                doc = next(docs)
                assert (doc["family"], int(doc["rep"])) == (f, rep)
                a = doc["old"]
                w = widths(a)
                assert len(a) == 64 and positions(doc["widths"]) == w
                assert (int(doc["runs"]), int(doc["singletons"])) == (len(w), w.count(1))
                if f == "unique":
                    assert len(set(a)) == 64
                if f == "ribbons":
                    assert all(i in {1, 2, 4, 8} for i in w[:-1]) and w[-1] <= 8
                if f == "echoes":
                    assert a[:8] == a[16:24] == a[48:56]
                    assert a[8:16] == a[32:40] and a[40:48] == a[56:64]
                totals["documents"] += 1
                source, copied, copy_tapes = None, None, None
                for arm in arms:
                    h = next(histories)
                    assert key(h) == (f, rep, arm)
                    b = h["new"]
                    truth = [positions(h["truth_old"]), positions(h["truth_new"])]
                    keep = ["".join(x for i, x in enumerate(text) if i not in removed)
                            for text, removed in zip((a, b), truth)]
                    assert keep[0] == keep[1]
                    planted = sum(map(len, truth))
                    assert planted == int(h["planted"])
                    result = inspect(a, b)
                    assert result == (int(h["optimal"]), int(h["possible_edges"]), int(h["unique"]),
                                      positions(h["forced_old"]), positions(h["forced_new"])), (key(h), result)
                    optimal, _, unique, force_a, force_b = result
                    assert planted >= optimal
                    group = "longer" if planted > optimal else ("unique" if unique else "ambiguous")
                    assert h["class"] == group
                    if arm == "fresh" and f != "unique":
                        assert truth[0] == truth[1] and b[truth[1][0]] not in a
                        label, missed = fresh_ties(a, b, truth[1][0])
                        tie_stats[label] += 1
                        tie_stats["rightmost_misses"] += missed
                    if arm in ("adjacent", "flat", "edge"):
                        at, src = truth[1][0], int(h["source"])
                        if arm == "adjacent":
                            source, copied = src, b
                            assert at == src or at == src + 1
                        assert source == src and b == copied and b[at] == a[src]
                        assert b[:at] + b[at+1:] == a
                        if arm == "edge":
                            assert at == 0 or at + 1 == len(b) or b[at-1] != b[at] or b[at+1] != b[at]
                    if arm == "swap":
                        i, j = truth[0]
                        assert j == i + 1 and a[i] != a[j] and b[i:j+1] == a[i:j+1][::-1]
                    if arm in ("two", "two_fresh"):
                        assert truth[0] == truth[1] and truth[0][1] - truth[0][0] >= 2
                        assert all(a[i] != b[i] for i in truth[0])
                    if arm == "retype":
                        i, j = truth[0][0], truth[1][0]
                        assert a[i] == b[j] and abs(i-j) >= 2
                    totals["histories"] += 1
                    totals[group] += 1
                    sg = strata[f, arm]
                    sg.update({"n": 1, {"unique": "shortest_unique", "ambiguous": "shortest_ambiguous",
                              "longer": "plant_longer"}[group]: 1, "all_unique_optima": unique,
                               "invisible": int(a == b), "mean_planted": planted, "mean_optimal": optimal,
                               "true_old_lines": len(truth[0]), "true_new_lines": len(truth[1]),
                               "forced_old_lines": len(force_a), "forced_new_lines": len(force_b)})
                    results, predicted = {}, {}
                    for method in METHODS:
                        row = next(tapes)
                        assert key(row) == key(h) and row["method"] == method
                        pred = list(replay(a, b, row))
                        assert int(row["cost"]) >= optimal
                        if method != "patience":
                            assert int(row["cost"]) == optimal
                        exact = int(pred == truth)
                        assert exact == int(row["exact"])
                        predicted[method] = row["tape"]
                        results[method] = exact
                        x = stats[f, arm, method]
                        x["n"] += 1
                        x["exact_count"] += exact
                        x["exact_" + ("longer_plant" if group == "longer" else group)] += exact
                        x["mean_cost"] += int(row["cost"])
                        x["mean_hunks"] += int(row["hunks"])
                        x["long_count"] += int(row["cost"]) > optimal
                        x["mean_excess"] += int(row["cost"]) - optimal
                        val = expected(f, arm, w, method == "context")
                        if val is not None:
                            x["conditional_expectation"] += val
                        for side, y, z in zip(("old", "new"), pred, truth):
                            tp = len(set(y).intersection(z))
                            assert tp == int(row[side+"_tp"]) and int(y == z) == int(row[side+"_exact"])
                            x[side+"_exact"] += y == z
                            if z:
                                x[side+"_nonempty"] += 1
                                x[side+"_f1"] += 2 * tp / (len(y) + len(z))
                            else:
                                x[side+"_spurious"] += bool(y)
                        totals["patches"] += 1
                    if arm == "adjacent":
                        copy_tapes = predicted
                    if arm in ("flat", "edge"):
                        assert predicted == copy_tapes
                    for l, r in (("context", "myers"), ("patience", "myers"), ("context", "patience")):
                        contrasts[f, arm, l, r].append((results[l], results[r]))
                    for bonus, tie in itertools.product(("0", "1"), ("MDI", "MID")):
                        extra = next(supplement)
                        assert key(extra) == key(h) and (extra["bonus"], extra["tie"]) == (bonus, tie)
                        pred = list(replay(a, b, extra))
                        assert int(extra["exact"]) == int(pred == truth) and int(extra["cost"]) == optimal
                        if (bonus, tie) == ("1", "MDI"):
                            assert extra["tape"] == predicted["context"]
                        label = (f, arm, bonus, tie)
                        extras[label, "n"] += 1
                        extras[label, "exact"] += pred == truth
                        extras[label, "hunks"] += int(extra["hunks"])
                        totals["diagnostics"] += 1
        for stream in (docs, histories, tapes):
            assert next(stream, None) is None
        checked = set()
        for row in table(path / "summary.csv"):
            label = (row["family"], row["arm"], row["method"])
            assert label not in checked
            checked.add(label)
            x = stats[label]
            assert x["n"] == 1024
            for k, val in row.items():
                if k in ("family", "arm", "method"):
                    continue
                if k in ("mean_cost", "mean_hunks", "mean_excess", "old_exact", "new_exact"):
                    want = x[k]/1024
                elif k == "conditional_expectation":
                    want = x[k]/1024 if k in x else None
                elif k in ("old_f1", "new_f1", "old_spurious", "new_spurious"):
                    den = x[k.split("_")[0]+"_nonempty"]
                    if k.endswith("spurious"):
                        den = 1024-den
                    want = x[k]/den if den else None
                elif k.endswith("_rate"):
                    want = x[k.replace("_rate", "_count")]/1024
                else:
                    want = x[k]
                near(val, want)
        assert set(stats) == checked
        for r in table(path / "strata.csv"):
            x = strata.pop((r["family"], r["arm"]))
            for k in set(r) - {"family", "arm"}:
                near(r[k], x[k]/1024 if k.startswith("mean_") else x[k])
        assert not strata
        for r in table(path / "paired.csv"):
            f, arm, left, right = (r[k] for k in ("family", "arm", "first", "second"))
            pair = contrasts.pop((f, arm, left, right))
            assert len(pair) == int(r["n"]) == 1024
            c = Counter(pair)
            for k, p in zip(("first_only", "second_only", "both", "neither"),
                            ((1,0), (0,1), (1,1), (0,0))):
                assert int(r[k]) == c[p]
            diffs = [u-v for u, v in pair]
            mean = statistics.mean(diffs)
            e = 1.96 * statistics.stdev(diffs) / math.sqrt(len(pair))
            for k, val in zip(("delta", "low95", "high95"), (mean, mean-e, mean+e)):
                near(r[k], val)
            u, v = stats[f, arm, left], stats[f, arm, right]
            k = "conditional_expectation"
            near(r["conditional_delta"], (u[k]-v[k])/1024 if k in u and k in v else None)
        assert not contrasts
        print(f"{stage}: all geometry, costs, labels, tapes, metrics, strata and pairs verified", flush=True)
    assert next(supplement, None) is None
    for r in table(data / "exploratory/summary.csv"):
        label = tuple(r[k] for k in ("family", "arm", "bonus", "tie"))
        n = extras.pop((label, "n"))
        count = extras.pop((label, "exact"))
        assert int(r["n"]) == n == 1024 and int(r["exact_count"]) == count
        near(r["exact_rate"], count/n)
        near(r["mean_hunks"], extras.pop((label, "hunks"))/n)
    assert not extras
    print("Verified counts", dict(totals))
    print("Exploratory fresh-replacement enumeration", dict(tie_stats))
    assert totals["histories"] == 53248 and totals["patches"] == 159744
    assert totals["diagnostics"] == 212992


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O. Assertions perform the checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, nargs="?", default=ROOT/"data")
    args = parser.parse_args()
    for item in ("PREREGISTRATION", "RUST_SOURCE", "RESULTS", "EXPLORATORY_PLAN", "EXPLORATORY_RESULTS"):
        verify_hashes(item)
    check(args.data)
