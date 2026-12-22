#!/usr/bin/env python3
"""Rebuild exogenous inputs from the frozen design and check every observed row.

This additional QA pass complements independent.py, which deliberately starts
from observed clock and event rows without knowing the generator internals.
"""
import csv
import itertools
import sys
from functools import lru_cache
from pathlib import Path

MASK = (1 << 64) - 1


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: expected {expected}, observed {actual}")


def manifest():
    for key in ("twin", "step", "tie"):
        yield (key, "exact", 0, 0, 0, 0, 0, 0, 0)
    main = [(0, 12, 60), (0, 100, 500), (-8, 0, 8), (0, 8), (1, 8), (-40, 0, 40)]
    shifted = [(24,), (250,), (-5, 5), (5,), (4,), (-20, 0, 20)]
    for code, name, seeds, grid in [
        ("d", "development", range(1, 17), main),
        ("h", "fresh", range(1001, 1009), main),
        ("x", "shifted", range(2001, 2009), shifted),
    ]:
        for index, factors in enumerate(itertools.product(seeds, *grid)):
            yield (f"{code}{index:05}", name, *factors)


def random_word(seed, index):
    """Compute by ordinal instead of using mutable PRNG state."""
    z = (seed + index * 0x9E3779B97F4A7C15) & MASK
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9 & MASK
    z = (z ^ (z >> 27)) * 0x94D049BB133111EB & MASK
    return z ^ (z >> 31)


def perm(seed, index, profile):
    v = list(profile)
    for step in range(3):
        i = 3 - step
        j = random_word(seed, index + step) % (i + 1)
        v[i], v[j] = v[j], v[i]
    return v


def expand(specs):
    return sorted((t, tx, phase, (a, b, b, a)[phase])
                  for tx, (a, b, times) in enumerate(specs)
                  for phase, t in enumerate(times))


@lru_cache(None)
def generated(seed, link, burst):
    ranks = perm(seed, 1, range(4))
    txs = []
    for tx in range(48):
        start = 4 + 5 * tx
        a, b, offset, jitter, service = [
            random_word(seed, start + k) % m
            for k, m in enumerate((4, 3, 20_000, 2_000, 3_000))
        ]
        b = [node for node in range(4) if node != a][b]
        t0 = (tx - tx % burst) * 1_000_000 + 500_000 + offset
        t1 = t0 + 10_000 + jitter + (1 if ranks[a] < ranks[b] else -1) * link * 1000
        t2 = t1 + 500 + service
        # The round trip is independent of the direction and magnitude of link asymmetry.
        t3 = t0 + 20_000 + 2 * jitter + 500 + service
        txs.append((a, b, (t0, t1, t2, t3)))
    return expand(txs), txs[24][1], txs[24][2][1] + 1


def inputs(spec):
    name, split, seed, skew, drift, cal, link, burst, step = spec
    if split == "exact":
        first = (10_000, 12_000, 13_000, 15_000)
        txs = [(0, 1, first)] if name != "tie" else [(3, 0, first)]
        clocks = [(0, 0, 5000, 5000, 0, 0)] * 4
        if name == "twin":
            txs.append((2, 3, (11_000, 17_000, 18_000, 20_000)))
            clocks[1] = (0, 0, 9000, 1000, 0, 0)
        elif name == "step":
            clocks[1] = (0, 0, 5000, 5000, 12_500, -40_000)
        else:
            clocks[0] = (-2000, 0, 5000, 5000, 0, 0)
        return expand(txs), clocks
    events, target, when = generated(seed, link, burst)
    offsets = perm(seed, 244, (-skew, -skew//2, skew//2, skew))
    drifts = perm(seed, 247, (-drift, -drift//2, drift//2, drift))
    signs = perm(seed, 250, (-1, -1, 1, 1))
    clocks = [(offsets[i] * 1000, drifts[i],
               10_000 + 1000 * cal * signs[i], 10_000 - 1000 * cal * signs[i],
               when, 1000 * step if target == i else 0) for i in range(4)]
    return events, clocks


def records(directory, file):
    with (directory / file).open(newline="", encoding="utf-8") as f:
        rows = csv.reader(f)
        next(rows)
        yield from rows


def main(directory):
    traces = records(directory, "traces.csv")
    clocks = records(directory, "clocks.csv")
    events = records(directory, "events.csv")
    count = total = 0
    for spec in manifest():
        key = spec[0]
        check(next(traces), list(map(str, spec)), f"{key} factors")
        expected, profile = inputs(spec)
        for node, clock in enumerate(profile):
            check(next(clocks), [key, str(node), *map(str, clock)], f"{key} node {node}")
        sequence = [0] * 4
        for i, (t, tx, phase, node) in enumerate(expected):
            sequence[node] += 1
            row = next(events)
            actual = tuple(row[:6] + row[8:9])
            check(actual, tuple(map(str, (key, i, tx, phase, node, sequence[node], t))),
                  f"{key} event {i}")
        total += len(expected)
        count += 1
    for it in (traces, clocks, events):
        check(next(it, None), None, "unexpected extra record")
    print(f"Design replay OK traces={count} node_clocks={4*count} events={total}")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
