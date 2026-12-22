#!/usr/bin/env python3
"""Independently check a Rust variance run with Python 3.9+ and no packages.

Usage: python3 tools/independent_check.py RESULTS_DIR [--all]

All input oracles are checked. By default, replay all available estimator rows
in a deterministic stratified sample of cases. --all replays every known row.
The replay assumes round-to-nearest-even binary64 for each Python float op.
"""
import argparse
import csv
import math
import re
import struct
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

MASK = (1 << 64) - 1
SEQUENTIAL = {"raw", "two_pass", "corrected", "welford", "shifted"}
MERGED = {"chan", "chan_shift"}
ORDERS = {"given", "ascending", "descending", "extremes"}
TREES = {"left", "right", "balanced"}


def require(condition, message):
    # Do not disable checks when called as python -O.
    if not condition:
        raise ValueError(message)


def words(seed):
    state = seed
    while True:
        state = (state + 0x9E3779B97F4A7C15) & MASK
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        yield z ^ (z >> 31)


@lru_cache(maxsize=16)
def ticks(dist, seed, n):
    stream = words(seed)
    if dist == "uniform":
        return tuple((next(stream) >> 52) - 2048 for _ in range(n))
    if dist == "triangular":
        return tuple((next(stream) >> 52) - (next(stream) >> 52)
                     for _ in range(n))
    if dist == "alternating":
        return tuple(i & 1 for i in range(n))
    if re.fullmatch(r"rare[1-9][0-9]*", dist):
        level = int(dist[4:])
        return (level,) * (n - 1) + (level - 1,)
    raise ValueError(f"unknown distribution {dist!r}")


def round_integer(x):
    """Round a signed integer to a 53-significant-bit integer, ties to even.

    All values here are in units of the power-of-two tick. This integer
    calculation also handles values straddling a power-of-two boundary.
    """
    bits_lost = abs(x).bit_length() - 53
    if bits_lost <= 0:
        return x
    step = 1 << bits_lost
    high, low = divmod(abs(x), step)
    if 2 * low > step or (2 * low == step and high & 1):
        high += 1
    return (-high if x < 0 else high) * step


def centered_numerator(hist, n):
    """Compute the exact sum of squared centered, scaled values divided by n."""
    total = sum(t * count for t, count in hist.items())
    ss = sum(count * (n * t - total) ** 2 for t, count in hist.items())
    numerator, residue = divmod(ss, n)
    require(residue == 0, "nonintegral oracle numerator")
    return numerator


@lru_cache(maxsize=64)
def latent(dist, seed, n):
    hist = Counter(ticks(dist, seed, n))
    return hist, centered_numerator(hist, n)


@lru_cache(maxsize=4096)
def oracle(dist, seed, n, anchor):
    hist, original = latent(dist, seed, n)
    stored = Counter()
    changed = 0
    for t, count in hist.items():
        actual = round_integer(anchor + t) - anchor
        stored[actual] += count
        if actual != t:
            changed += count
    return original, centered_numerator(stored, n), changed


@dataclass(frozen=True)
class Case:
    id: int
    suite: str
    dist: str
    seed: int
    n: int
    p: int
    scale: int
    base_q: int

    @property
    def anchor(self):
        return self.base_q << (self.p + 8)  # B/h


def inputs(case, order):
    seq = ticks(case.dist, case.seed, case.n)
    anchor = case.anchor
    x = [math.ldexp(round_integer(anchor + t), case.scale - 10) for t in seq]
    if order == "given":
        return x
    x.sort(reverse=(order == "descending"))
    if order == "extremes":
        return [x[i // 2] if i % 2 == 0 else x[-1 - i // 2]
                for i in range(case.n)]
    require(order in ("ascending", "descending"), f"bad order {order}")
    return x


def sequential(x, method):
    # Python 3.12 and newer may compensate sum(float), so use explicit loops.
    if method in ("raw", "two_pass", "corrected"):
        total, ss = 0.0, 0.0
        for v in x:
            total += v
            if method == "raw":
                ss += v * v
        mu = total / len(x)
        if method == "raw":
            return ss / len(x) - mu * mu
        residual_sum = 0.0
        for v in x:
            d = v - mu
            ss += d * d
            if method == "corrected":
                residual_sum += d
        if method == "corrected":
            ss -= (residual_sum * residual_sum) / len(x)
        return ss / len(x)
    return block(x)[2] / len(x)


def block(x):
    mu, m2 = 0.0, 0.0
    for count, v in enumerate(x, 1):
        diff = v - mu
        mu += diff / count
        m2 += diff * (v - mu)
    return len(x), mu, m2


def join(a, b):
    na, ma, ssa = a
    nb, mb, ssb = b
    n = na + nb
    d = mb - ma
    return n, ma + d * (nb / n), (ssa + ssb) + (d * d) * ((na * nb) / n)


def reduce_blocks(blocks, tree):
    if tree == "left":
        acc = blocks[0]
        for right in blocks[1:]:
            acc = join(acc, right)
        return acc
    if tree == "right":
        acc = blocks[-1]
        for left in reversed(blocks[:-1]):
            acc = join(left, acc)
        return acc
    require(tree == "balanced", f"bad tree {tree}")
    while len(blocks) > 1:
        joined = [join(a, b) for a, b in zip(blocks[::2], blocks[1::2])]
        if len(blocks) % 2:
            joined.append(blocks[-1])
        blocks = joined
    return blocks[0]


def bits(x):
    return struct.pack(">d", x).hex()


def replay(case, order, rows):
    x = inputs(case, order)
    shifted = [v - x[0] for v in x]
    leaves = {}
    for (method, chunk, tree), target in rows.items():
        data = shifted if method in ("shifted", "chan_shift") else x
        if method in SEQUENTIAL:
            estimate = sequential(data, method)
        else:
            key = (method, chunk)
            if key not in leaves:
                leaves[key] = [block(data[i:i + chunk])
                               for i in range(0, case.n, chunk)]
            n, _, m2 = reduce_blocks(leaves[key], tree)
            require(n == case.n, f"case {case.id} lost samples during merge")
            estimate = m2 / n
        actual = bits(estimate)
        require(actual == target,
                f"case {case.id} {order} {method} chunk={chunk} {tree}: "
                f"Rust {target}, replay {actual}")


def rows_at(path, required):
    with path.open(newline="", encoding="utf-8") as src:
        reader = csv.DictReader(src)
        header = reader.fieldnames or []
        missing = set(required.split()) - set(header)
        require(not missing, f"{path}: missing {sorted(missing)}")
        require(len(set(header)) == len(header), f"{path}: duplicate column")
        for row in reader:
            require(None not in row and None not in row.values(),
                    f"{path}:{reader.line_num}: uneven column count")
            yield row


def check_cases(path):
    cases = {}
    fields = "id suite dist seed n p scale base_q latent_num stored_num changed"
    for r in rows_at(path, fields):
        c = Case(int(r["id"]), r["suite"], r["dist"], int(r["seed"]),
                 int(r["n"]), int(r["p"]), int(r["scale"]), int(r["base_q"]))
        require(c.id not in cases, f"duplicate case {c.id}")
        require(c.suite and 0 <= c.seed <= MASK and c.n > 0 and c.p >= 0,
                f"case {c.id}: invalid metadata")
        expected = oracle(c.dist, c.seed, c.n, c.anchor)
        found = tuple(int(r[k]) for k in ("latent_num", "stored_num", "changed"))
        require(found == expected, f"case {c.id}: Rust {found}, oracle {expected}")
        cases[c.id] = c
    require(cases, "no input cases")
    return cases


def sample(cases):
    # Use only design variables, never the observed error or sign.
    suites = defaultdict(list)
    for case in cases.values():
        suites[case.suite].append(case)
    chosen = set()
    for group in suites.values():
        group.sort(key=lambda c: (c.p, c.n, c.scale, c.seed, c.id))
        for i in range(5):
            chosen.add(group[(len(group) - 1) * i // 4].id)
        chosen.add(max(group, key=lambda c: c.n).id)
        for p in (42, 43, 52):
            first = next((c for c in group if c.p == p), None)
            if first:
                chosen.add(first.id)
        chosen.update(c.id for c in group if c.dist.startswith("rare"))
    return chosen


def check_estimates(path, cases, chosen):
    groups = defaultdict(dict)
    seen = set()
    skipped = 0
    for r in rows_at(path, "id order method chunk tree bits"):
        case_id = int(r["id"])
        require(case_id in cases, f"unknown case {case_id}")
        method, tree = r["method"], r["tree"]
        if method not in SEQUENTIAL | MERGED:
            skipped += 1
            continue
        order, chunk, target = r["order"], int(r["chunk"]), r["bits"].lower()
        require(order in ORDERS, f"case {case_id}: bad order {order}")
        require(re.fullmatch("[0-9a-f]{16}", target),
                f"case {case_id}: malformed binary64 bits {target!r}")
        valid = (chunk == 0 and tree == "none" if method in SEQUENTIAL
                 else chunk > 0 and tree in TREES)
        require(valid, f"case {case_id}: invalid chunk or tree for {method}")
        key = (case_id, order, method, chunk, tree)
        require(key not in seen, f"duplicate estimate {key}")
        seen.add(key)
        if case_id in chosen:
            groups[case_id, order][method, chunk, tree] = target
    missing = cases.keys() - {k[0] for k in seen}
    require(not missing, f"{len(missing)} cases have no recognized estimates")
    counts = Counter()
    for (case_id, order), rows in groups.items():
        replay(cases[case_id], order, rows)
        counts.update(k[0] for k in rows)
    require(counts, "no selected estimates to verify")
    return counts, len(seen), skipped


def self_test():
    require(sys.float_info.radix == 2 and sys.float_info.mant_dig == 53,
            "binary64 Python floats required")
    require(next(words(0)) == 0xE220A8397B1DCDAF, "SplitMix64 fixture failed")
    a = 1 << 53
    for sign in (-1, 1):
        for i, rounded in [(-1, -1), (0, 0), (1, 0), (2, 2), (3, 4)]:
            require(round_integer(sign * (a + i)) == sign * (a + rounded),
                    "rounding fixture failed")
    require(oracle("alternating", 0, 5, a) == (6, 0, 2),
            "storage-collapse fixture failed")
    for name, result in [("rare1", 0.75), ("rare2", 0.0)]:
        c = Case(0, "test", name, 0, 4, 42, 10, 4)
        require(oracle(name, 0, 4, c.anchor) == (3, 3, 0),
                "rare-value oracle fixture failed")
        x = inputs(c, "ascending")
        require(sequential(x, "welford") == result, "Welford fixture failed")
        require(sequential(x, "corrected") == 3 / 16, "correction fixture failed")
        require(sequential([v - x[0] for v in x], "shifted")
                == math.nextafter(3 / 16, math.inf), "shifted fixture failed")
    for tree in TREES:
        require(reduce_blocks([block([v]) for v in (1., 2., 3.)], tree)
                == (3, 2.0, 2.0), "merge fixture failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", type=Path)
    parser.add_argument("--all", action="store_true",
                        help="replay all recognized estimator rows")
    args = parser.parse_args()
    self_test()
    cases = check_cases(args.results_dir / "cases.csv")
    chosen = set(cases) if args.all else sample(cases)
    counts, total, skipped = check_estimates(args.results_dir / "estimates.csv",
                                             cases, chosen)
    detail = ", ".join(f"{k}={counts[k]}" for k in sorted(counts))
    print(f"Verified {len(cases)} exact case oracles. Binary64 match on "
          f"{sum(counts.values())}/{total} known estimates in "
          f"{len(chosen)} cases ({detail}). Unknown methods skipped: {skipped}.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, ArithmeticError, csv.Error) as exc:
        sys.exit(f"independent_check: {exc}")
