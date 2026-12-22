#!/usr/bin/env python3
"""Audit raw geometry witnesses using only the Python standard library.

Run from the study directory. The geometry, weights and shortest distance
algorithms here are independent of the measurement implementation. Costs
inside the oracle are integers in 10^-24 ticks. A square root is rounded
down by less than 10^-24 tick before multiplying by its coefficient.
"""

import argparse
import csv
import hashlib
import math
import re
from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

T = 240
WIDTH, HEIGHT = 24 * T, 18 * T
SCALE = 10**24
UNIT = T * SCALE
EPS = 1e-9
TOL = UNIT // 10**9
DENOMS = (1, 2, 4, 8, 16)
STENCILS = (4, 8, 16, 32)
R2, R5, R10, R13 = (math.isqrt(n * SCALE**2) for n in (2, 5, 10, 13))
PROTOCOL = Path(__file__).resolve().parents[1] / "protocol"
FROZEN = "e4333a418cbe828b25f1385653c295b03e9feada0201d3050f227ed785640b1e"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def tick(token):
    value = Fraction(token) * T
    require(value.denominator == 1, "coordinate not exactly representable in ticks")
    return int(value)


@dataclass(frozen=True)
class Scene:
    name: str
    start: tuple
    goal: tuple
    rects: tuple

    def vertices(self):
        corners = [(x, y) for l, b, r, t in self.rects
                   for x in (l, r) for y in (b, t)]
        return [self.start, self.goal] + corners

    def free_count(self, q):
        # Rectangles are disjoint. Count strictly interior lattice points.
        h = T // q
        def count(a, b):
            return (b - 1) // h - a // h
        return ((24 * q + 1) * (18 * q + 1)
                - sum(count(l, r) * count(b, t) for l, b, r, t in self.rects))


def scenes(panel):
    receipt = (PROTOCOL / "SHA256SUMS").read_bytes()
    require(hashlib.sha256(receipt).hexdigest() == FROZEN, "wrong protocol receipt")
    for line in receipt.decode().splitlines():
        digest, name = line.split()
        expected = (PROTOCOL.parent / name).read_bytes()
        require(hashlib.sha256(expected).hexdigest() == digest, f"changed protocol file {name}")
    splits = {"calibration": {"control", "phase"}, "held": {"held"}}[panel]
    with (PROTOCOL / "cases.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            if row["split"] not in splits:
                continue
            sx, sy, gx, gy = [tick(row[k]) for k in ("sx", "sy", "gx", "gy")]
            boxes = tuple(tuple(map(tick, s.split()))
                          for s in row["rectangles"].split("|") if s)
            yield Scene(row["id"], (sx, sy), (gx, gy), boxes)


def crosses(a, z, box):
    """Strict overlap on x, y, and the normal to segment az.

    The last comparison projects the doubled center and the full widths.
    Equality is separation for an open rectangle, including corner contact.
    """
    x, y = a
    u, v = z
    l, b, r, t = box
    if max(x, u) <= l or min(x, u) >= r or max(y, v) <= b or min(y, v) >= t:
        return False
    if a == z:
        return True  # the point passed both strict box tests
    dx, dy = u - x, v - y
    return abs(dx * (b + t - 2*y) - dy * (l + r - 2*x)) < (
        abs(dx) * (t - b) + abs(dy) * (r - l))


def visible(a, z, boxes):
    return not any(crosses(a, z, box) for box in boxes)


def cost(dx, dy, k):
    """Explicit formulas in the octant 0 <= y <= x, returned in sub-ticks."""
    x, y = max(abs(dx), abs(dy)), min(abs(dx), abs(dy))
    if k == 0:
        return math.isqrt((x*x + y*y) * SCALE**2)
    if k == 4:
        return (x + y) * SCALE
    if k == 8:
        return (x - y) * SCALE + y * R2
    if k == 16:
        if 2*y <= x:
            return (x - 2*y) * SCALE + y * R5
        return (x - y) * R5 + (2*y - x) * R2
    require(k == 32, "wrong stencil")
    if 3*y <= x:
        return (x - 3*y) * SCALE + y * R10
    if 2*y <= x:
        return (x - 2*y) * R10 + (3*y - x) * R5
    if 3*y <= 2*x:
        return (2*x - 3*y) * R5 + (2*y - x) * R13
    return (x - y) * R13 + (3*y - 2*x) * R2


def directions():
    """Each prefix of size k is the full stencil. Adjacent entries are reverses."""
    out = []
    for x, y in ((1, 0), (1, 1), (2, 1), (3, 1), (3, 2)):
        rotations = sorted({(i * a, j * b)
                            for a, b in ((x, y), (y, x))
                            for i in (-1, 1) for j in (-1, 1)})
        for a, b in rotations:
            if a > 0 or (a == 0 and b > 0):
                out.extend([(a, b), (-a, -b)])
    require(len(set(out)) == len(out) == 32, "direction construction failed")
    return out


DIRS = directions()


def reference_labels(scene, k):
    """All-pairs Floyd-Warshall on an independently assembled visibility graph."""
    pts = scene.vertices()
    n = len(pts)
    dist = [[math.inf] * n for _ in pts]
    for i, a in enumerate(pts):
        dist[i][i] = 0
        for j in range(i):
            z = pts[j]
            if visible(a, z, scene.rects):
                dist[i][j] = dist[j][i] = cost(z[0] - a[0], z[1] - a[1], k)
    for mid in range(n):
        for row in dist:
            for j in range(n):
                row[j] = min(row[j], row[mid] + dist[mid][j])
    return dict(zip(pts, dist[0]))


def grid_graph(scene, q):
    """Test each undirected candidate once. Store incidence as a bit mask."""
    h = T // q
    cols, rows = 24*q + 1, 18*q + 1
    moves = [(dx*h, dy*h, dx + cols*dy, cost(dx*h, dy*h, 0)) for dx, dy in DIRS]
    masks = [0] * (cols*rows)
    for node in range(len(masks)):
        x, y = (node % cols) * h, (node // cols) * h
        for i in range(0, 32, 2):
            dx, dy, offset, _ = moves[i]
            u, v = x + dx, y + dy
            if (0 <= u <= WIDTH and 0 <= v <= HEIGHT
                    and visible((x, y), (u, v), scene.rects)):
                masks[node] |= 1 << i
                masks[node + offset] |= 1 << (i + 1)
    return moves, masks


def grid_labels(scene, q, k, graph):
    """Queue-based Bellman-Ford, run to exhaustion without goal stopping."""
    moves, masks = graph
    cols, h = 24*q + 1, T // q
    source = scene.start[0] // h + cols * (scene.start[1] // h)
    d = [math.inf] * len(masks)
    d[source] = 0
    queue = deque([source])
    pending = bytearray(len(masks))
    pending[source] = 1
    allowed = (1 << k) - 1
    while queue:
        u = queue.popleft()
        pending[u] = 0
        edges = masks[u] & allowed
        while edges:
            bit = edges & -edges
            edges -= bit
            _, _, offset, weight = moves[bit.bit_length() - 1]
            v = u + offset
            trial = d[u] + weight
            if trial < d[v]:
                d[v] = trial
                if not pending[v]:
                    pending[v] = 1
                    queue.append(v)
    return {((i % cols)*h, (i // cols)*h): val for i, val in enumerate(d)
            if val != math.inf}


def read_rows(path, expected, grid):
    header = ("id,q,k,cost,length,turns,settled,attempts,path" if grid else
              "id,k,cost,length,turns,settled,pairs,path")
    records = {}
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        require(reader.fieldnames == header.split(","), f"{path}: unexpected header")
        for row in reader:
            require(None not in row and None not in row.values(), f"{path}: malformed row")
            key = (row["id"], int(row.get("q", 0)), int(row["k"]))
            require(key in expected and key not in records, f"{path}: unexpected/duplicate {key}")
            records[key] = row
    require(set(records) == expected, f"{path}: missing {sorted(expected - set(records))}")
    return records


def check_path(scene, q, k, row, labels):
    key = f"{scene.name} q={q} k={k}"
    def check(ok, problem):
        require(ok, f"{key}: {problem}")

    check(re.fullmatch(r"[0-9]+:[0-9]+( [0-9]+:[0-9]+)+", row["path"]), "path syntax")
    path = [tuple(map(int, s.split(":"))) for s in row["path"].split()]
    check(path[0] == scene.start and path[-1] == scene.goal, "wrong endpoints")
    check(len(set(path)) == len(path), "repeated vertex")
    vertices = scene.vertices()
    h = T // q if q else 0
    allowed = {(i*h, j*h) for i, j in DIRS[:k]}
    for x, y in path:
        check(0 <= x <= WIDTH and 0 <= y <= HEIGHT, "point outside the domain")
        if q:
            check(x % h == 0 and y % h == 0, "point off grid")
        else:
            check((x, y) in vertices, "reference vertex absent from visibility graph")

    length = weight = turns = max_prefix = 0
    prev = None
    for a, z in zip(path, path[1:]):
        dx, dy = z[0] - a[0], z[1] - a[1]
        check(not q or (dx, dy) in allowed, f"forbidden move {a} to {z}")
        check(visible(a, z, scene.rects), f"interior crossing {a} to {z}")
        length += cost(dx, dy, 0)
        weight += cost(dx, dy, 0 if q else k)
        factor = math.gcd(dx, dy)
        ray = (dx // factor, dy // factor)
        turns += int(prev is not None and prev != ray)
        prev = ray
        if labels is not None:
            check(z in labels and labels[z] != math.inf, "unreachable prefix")
            max_prefix = max(max_prefix, abs(weight - labels[z]))
    check(max_prefix <= TOL, "witness prefix is not shortest")
    check(turns == int(row["turns"]), "wrong turns")
    length_error = abs(length / UNIT - float(row["length"]))
    cost_error = abs(weight / UNIT - float(row["cost"]))
    check(length_error <= EPS and cost_error <= EPS, "length or cost mismatch")

    settled = int(row["settled"])
    lo, hi = len(path), scene.free_count(q) if q else len(vertices)
    if q:
        check(int(row["attempts"]) == (settled-1)*k, "wrong attempted moves")
    else:
        check(int(row["pairs"]) == len(vertices)*(len(vertices)-1)//2, "wrong pair count")
    # Positive edge costs imply every strictly closer vertex has already been
    # settled. The tolerance band covers priority ties and floating rounding.
    method, optimum, opt_error = "", None, None
    recreated = delta = ""
    if labels is not None:
        optimum = labels[scene.goal]
        lo = max(lo, 1 + sum(v < optimum - TOL for v in labels.values()))
        hi = min(hi, sum(v <= optimum + TOL for v in labels.values()))
        method = "bellman_ford" if q else "floyd_warshall"
        if q:
            # Additional diagnostic, outside the registered pass criteria.
            # Strictly positive edges put every predecessor of an equal-cost
            # goal competitor earlier in the queue. Break exact sub-tick ties
            # by increasing row-major order. Compare, but do not enforce it.
            gx, gy = scene.goal
            recreated = 1 + sum(d < optimum or (d == optimum and (y, x) < (gy, gx))
                                for (x, y), d in labels.items())
            delta = settled - recreated
    check(lo <= settled <= hi, f"settled {settled} outside [{lo}, {hi}]")
    if not scene.rects:
        direct = cost(scene.goal[0]-scene.start[0], scene.goal[1]-scene.start[1], k)
        check(abs(direct - weight) <= TOL, "closed-form distance mismatch")
        if optimum is None:
            optimum = direct
        method = (method + "+" if method else "") + "closed_form"
    if optimum is not None:
        opt_error = abs(optimum / UNIT - float(row["cost"]))
        check(opt_error <= EPS, "wrong optimum")

    return dict(id=scene.name, kind="grid" if q else "reference", q=q, k=k,
                segments=len(path)-1, turns=turns, settled=settled,
                settled_min=lo, settled_max=hi, settled_recreated=recreated,
                settled_delta=delta, checked_length=length/UNIT,
                checked_cost=weight/UNIT, length_abs_error=length_error,
                cost_abs_error=cost_error, optimum_method=method,
                oracle_optimum=optimum/UNIT if optimum is not None else "",
                optimum_abs_error=opt_error if opt_error is not None else "",
                max_prefix_abs_error=max_prefix/UNIT if labels is not None else "")


def audit(panel, source, destination, all_grids=False):
    cases = list(scenes(panel))
    grid = read_rows(source / "grid.csv",
                     {(s.name, q, k) for s in cases for q in DENOMS for k in STENCILS}, True)
    ref = read_rows(source / "reference.csv",
                    {(s.name, 0, k) for s in cases for k in (0, *STENCILS)}, False)
    results = []
    for scene in cases:
        name = scene.name
        v = {}
        for k in (0, *STENCILS):
            row = ref[name, 0, k]
            results.append(check_path(scene, 0, k, row, reference_labels(scene, k)))
            v[k] = float(row["cost"])
        previous = {}
        for q in DENOMS:
            graph = grid_graph(scene, q) if q <= 2 or all_grids else None
            current = {}
            for k in STENCILS:
                row = grid[name, q, k]
                labels = grid_labels(scene, q, k, graph) if graph is not None else None
                results.append(check_path(scene, q, k, row, labels))
                current[k] = float(row["cost"])
                key = f"{name} q={q} k={k}"
                require(v[0] <= v[k] + EPS and v[k] <= current[k] + EPS,
                        f"{key}: failed E <= S <= L")
                if previous:
                    require(current[k] <= previous[k] + EPS, f"{key}: grid monotonicity")
                if k > 4:
                    require(v[k] <= v[k//2] + EPS and current[k] <= current[k//2] + EPS,
                            f"{key}: stencil monotonicity")
            previous = current
    with destination.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=results[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(f"PASS {panel}: {len(grid)} grid + {len(ref)} reference paths, "
          f"{sum(r['segments'] for r in results)} segments")
    ranked = [r for r in results if r["settled_delta"] != ""]
    flags = [r for r in ranked if r["settled_delta"] != 0]
    print(f"  Extra settlement diagnostic: {len(flags)} discrepancies in {len(ranked)} grids")
    for r in flags:
        print(f"  FLAG {r['id']} q={r['q']} k={r['k']}: reported minus "
              f"reconstructed settlements = {r['settled_delta']:+d}")
    for method in ("bellman_ford", "floyd_warshall", "closed_form"):
        print(f"  {method}: {sum(method in r['optimum_method'] for r in results)} optima")
    for field in ("length_abs_error", "cost_abs_error", "optimum_abs_error", "max_prefix_abs_error"):
        print(f"  max {field}: {max(r[field] for r in results if r[field] != ''):.4g} units")


def exact_midpoints(a, z, box):
    """Synthetic SAT test only. Sample every interval cut by rectangle sides."""
    l, b, r, t = box
    cuts = {Fraction(0), Fraction(1)}
    for axis, sides in enumerate(((l, r), (b, t))):
        delta = z[axis] - a[axis]
        if delta:
            for side in sides:
                s = Fraction(side - a[axis], delta)
                if 0 < s < 1:
                    cuts.add(s)
    cuts = sorted(cuts)
    for s0, s1 in zip(cuts, cuts[1:]):
        s = (s0 + s1) / 2
        x, y = (a[i] + s * (z[i] - a[i]) for i in (0, 1))
        if l < x < r and b < y < t:
            return True
    return False


def self_test():
    from itertools import product

    points = list(product(range(-3, 4), repeat=2))
    boxes = [(-1, -1, 1, 1), (-1, -2, 1, 0), (-3, 0, 0, 1)]
    for a, z, rect in product(points, points, boxes):
        require(crosses(a, z, rect) == exact_midpoints(a, z, rect),
                f"strict interior disagreement for {a}, {z}, {rect}")
    box = (2, 2, 4, 4)
    for a, z, expected in [
        ((0, 3), (6, 3), True), ((3, 0), (3, 6), True),
        ((0, 0), (6, 6), True), ((0, 3), (3, 3), True),
        ((2, 2), (4, 4), True), ((3, 3), (3, 3), True),
        ((0, 4), (6, 4), False), ((2, 0), (2, 6), False),
        ((0, 4), (4, 0), False), ((2, 2), (2, 2), False),
        ((0, 0), (2, 2), False), ((0, 5), (4, 1), True),
    ]:
        require(crosses(a, z, box) == crosses(z, a, box) == expected, "SAT test failed")
    for k in STENCILS:
        for x, y in DIRS[:k]:
            require(abs(cost(x, y, k) - cost(x, y, 0)) <= 2, "aligned direction")
    # Compare every unobstructed vertex with the formula in each stencil.
    scene = Scene("toy", (0, 0), (7*T, 4*T), ())
    graph = grid_graph(scene, 1)
    for k in STENCILS:
        labels = grid_labels(scene, 1, k, graph)
        require(len(labels) == scene.free_count(1) == 475, "disconnected toy grid")
        require(all(abs(value - cost(x, y, k)) <= TOL for (x, y), value in labels.items()),
                "synthetic grid optimum failed")
        require(reference_labels(scene, k)[scene.goal] == cost(7*T, 4*T, k),
                "synthetic reference failed")
    # One valid witness, then several bad rows that the verifier must reject.
    scene = Scene("toy", (0, 0), (2*T, 0), ())
    labels = grid_labels(scene, 1, 4, graph)
    row = dict(path="0:0 240:0 480:0", turns=0, length=2, cost=2, settled=4, attempts=12)
    require(check_path(scene, 1, 4, row, labels)["settled_delta"] == 0,
            "synthetic settlement rank")
    alternative = dict(row, settled=5, attempts=16)
    require(check_path(scene, 1, 4, alternative, labels)["settled_delta"] == 1,
            "nonfatal settlement mismatch")
    for key, value in (("path", "0:0 480:0"), ("path", "0:0 241:0 480:0"),
                       ("path", "0:0 240:0 0:0 480:0"), ("turns", 1), ("settled", 2),
                       ("attempts", 16), ("length", "nan"), ("cost", "1.999")):
        try:
            check_path(scene, 1, 4, {**row, key: value}, labels)
        except ValueError:
            pass
        else:
            raise ValueError(f"accepted invalid {key}={value}")
    # A narrow open rectangle crosses a horizontal edge with free endpoints.
    scene = Scene("sliver", (T, T), (3*T, T), ((T+1, T-1, T+2, T+1),))
    graph = grid_graph(scene, 1)
    require(grid_labels(scene, 1, 4, graph)[scene.goal] == 4*UNIT, "sliver was skipped")
    require(reference_labels(scene, 4)[scene.goal] == 2*UNIT + 2*SCALE, "sliver norm")
    print("PASS oracle synthetic tests: 7203 SAT comparisons, 1900 grid distances, "
          "eight rejected mutations, boundary and sliver checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--panel", choices=("calibration", "held"))
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--all-grids", action="store_true",
                        help="also recompute Bellman-Ford at q=4,8,16 (slower)")
    args = parser.parse_args()
    if args.self_test:
        self_test()
    elif args.panel and args.input and args.output:
        audit(args.panel, args.input, args.output, args.all_grids)
    else:
        parser.error("use --self-test or supply --panel, --input and --output")
