"""Independent 0-1 shortest paths on audit traces, plus budget and time checks."""
from __future__ import annotations
import argparse
from collections import deque
import csv
import functools
import json
from pathlib import Path
import subprocess

from .analyze import table
from .runner import ROOT, KERNEL, POLICIES, atomic, check, compile_kernel, kernel_input, parse


@functools.lru_cache(maxsize=8)
def graph(n, neighbours=4):
    """Build cylindrical adjacency without referring to the kernel's flood code."""
    w = 2*n
    offsets = [(dy, dx) for dy in (-1, 0, 1) for dx in (-1, 0, 1)
               if 0 < abs(dx)+abs(dy) <= (1 if neighbours == 4 else 2)]
    return [tuple((r+dy)*w+(c+dx) % w for dy, dx in offsets if 0 <= r+dy < n)
            for r in range(n) for c in range(w)]


def min_gap(open_cells, n, neighbours=4, path=False):
    """Minimum intact-cell count along a path, including both boundary cells."""
    w = 2*n
    size = n*w
    adj = graph(n, neighbours)
    distance = [size+1]*size
    pred = [-1]*size if path else None
    queue = deque()
    for i in range(w):
        cost = 1-open_cells[i]
        distance[i] = cost
        (queue.append if cost else queue.appendleft)(i)
    while queue:
        u = queue.popleft()
        if u >= size-w:
            best = distance[u]
            if not path:
                return best
            route = []
            while u != -1:
                route.append(u)
                u = pred[u]
            return best, route[::-1]
        for v in adj[u]:
            cost = 1-open_cells[v]
            candidate = distance[u]+cost
            if candidate < distance[v]:
                distance[v] = candidate
                if path:
                    pred[v] = u
                (queue.append if cost else queue.appendleft)(v)
    raise AssertionError("the full underlying grid must have a route")


def unpack(bits, n):
    values = bytearray()
    for digit in bits:
        code = int(digit, 16)
        values.extend((code&1, (code>>1)&1, (code>>2)&1, (code>>3)&1))
    return values[:2*n*n]


def get_trace(case, seed, p):
    raw = subprocess.check_output([KERNEL, "--trace"],
                                  input=kernel_input(case, seed, 1, p).encode())
    return [json.loads(line) for line in raw.splitlines()]


def audit(study, path, case_ids, count):
    cfg, cases = parse(ROOT/"configs"/f"{study}.json")
    subset = range(cfg["seed"], cfg["seed"] + count)
    with (path/study/"trials.csv").open() as f:
        ledger = {(r["case"], int(r["seed"]), r["policy"]): r for r in csv.DictReader(f)
                  if r["case"] in case_ids and int(r["seed"]) in subset}
    out = []
    for name in case_ids:
        p = cases[name]
        # The traces store the post-repair state. Audit only after-repair readouts.
        check(p["lag"] == 0, "delayed cases require a pre-repair trace")
        for seed in subset:
            first = {pol: p["horizon"]+1 for pol in POLICIES}
            last_used = {pol: 0 for pol in POLICIES}
            for row in get_trace(name, seed, p):
                if row["type"] != "step":
                    continue
                pol, t = row["policy"], row["t"]
                bits = int(row["bits"], 16)
                if pol == "bare":
                    bare = bits
                check((bare | bits) == bare, "repair made damage")
                check(last_used[pol] <= row["spent"] <= p["budget"], "stock increased")
                last_used[pol] = row["spent"]
                gap = min_gap(unpack(row["bits"], p["n"]), p["n"], p["neighbours"])
                check((gap == 0) == bool(row["crossing"]), "path mismatch")
                if gap == 0:
                    first[pol] = min(t, first[pol])
                if t == p["horizon"]:
                    target = ledger[name, seed, pol]
                    for key, value in dict(first=first[pol], damaged=bits.bit_count(),
                                           spent=row["spent"], erased=row["erased"],
                                           overlap=row["overlap"]).items():
                        check(value == int(target[key]), f"ledger disagreement at {key}")
                out.append(dict(study=study, case=name, seed=seed, policy=pol, event=t,
                                crossing=row["crossing"], min_intact_cells=gap))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT/"results")
    args = parser.parse_args()
    compile_kernel()
    path = args.root
    out = audit("main", path, ["edge","uniform","opposite","switch"], 4)
    out += audit("sensitivity", path, ["diagonal_edge", "diagonal_opposite"], 2)
    table(path/"audit"/"min_gaps.csv", out)
    report = dict(checked_states=len(out), crossings=sum(v["crossing"] for v in out),
                  unique_trajectories=sum(v["event"] == 1 for v in out),
                  discrepancies=0, compared="0-1 shortest path vs kernel flood, post-repair")
    atomic(path/"audit"/"paths.json", (json.dumps(report, indent=2)+"\n").encode())
    print(report)


if __name__ == "__main__":
    main()
