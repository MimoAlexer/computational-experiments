#!/usr/bin/env python3
"""Independent check of a deterministic subset of the paired raw rays.

Usage: python3 tools/independent.py results/plate.csv.gz [results/ring.csv.gz]

The verifier uses only Python's standard library and PROTOCOL.md. It reconstructs
the original camera and node locations from their seeds. It obtains material
intervals by partitioning at *all* candidate boundaries and classifying midpoints.
For the trilinear surface it sorts grid-plane crossings and recursively subdivides
Bernstein control polygons. It never solves for derivative roots.

Four unique pixels per condition are chosen from a separate deterministic stream.
Up to three rows per specified rare event are checked as well, deduplicating rays.
These extra examples are diagnostic, not a rate estimate. Depth tolerance is
absolute in world units. Blank depths must agree exactly with misses.
"""
import csv
import gzip
import itertools
import math
import sys
from pathlib import Path

SEED = 0x5344465F5448494E
MASK = (1 << 64) - 1
N = 40
EPS = 0.0001
TOL = 1e-8
X = (3 / math.sqrt(13), 2 / math.sqrt(13), 0.0)
Y = tuple(x / (7 * math.sqrt(13)) for x in (-12, 18, 13))
Z = (2 / 7, -3 / 7, 6 / 7)
CONDITIONS = list(itertools.product((1/16, 1/8, 1/4), (1/8, 1/4, 1/2, 1, 2, 4),
                                    range(8), (0, 60, 82)))
DEPTHS = ("true_t", "true_end", "grid_t", "eps_t",
          "exact_t", "unit_t", "divided_t", "guard_t")


def uniforms(seed):
    while True:
        seed = (seed + 0x9E3779B97F4A7C15) & MASK
        a = ((seed ^ (seed >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        b = ((a ^ (a >> 27)) * 0x94D049BB133111EB) & MASK
        yield ((b ^ (b >> 31)) >> 11) / (1 << 53)


grid_rng, pixel_rng = uniforms(SEED), uniforms(SEED ^ 1)
PHASES = [tuple(next(grid_rng) for _ in range(3)) for _ in range(8)]
PIXELS = [(3.5 * (x + next(pixel_rng)) / N - 1.75,
           3.5 * (y + next(pixel_rng)) / N - 1.75)
          for y in range(N) for x in range(N)]


def distance(scene, width, x, y, z):
    # Cartesian product of a planar footprint with a finite height interval.
    if scene == "plate":
        q = (abs(x) - 1.5, abs(y) - 1, abs(z) - width / 2)
    else:
        q = (abs(math.hypot(x, y) - 1.16) - width / 2, abs(z) - 0.375)
    return max(q) if max(q) <= 0 else math.hypot(*(max(0, d) for d in q))


def geometry(scene, width, u, y0, z0, dy, dz, exact):
    z_lim = width / 2 if scene == "plate" else 0.375
    events = [0.0, 6.0, (-z_lim - z0) / dz, (z_lim - z0) / dz]
    if dy:
        limits = [1.0] if scene == "plate" else [
            math.sqrt(r * r - u * u) for r in (1.16 - width / 2, 1.16 + width / 2)
            if r >= abs(u)]
        for lim in limits:
            events.extend(((-lim - y0) / dy, (lim - y0) / dy))
    cuts = sorted({t for t in events if 0 <= t <= 6})
    # On this jittered sensor tangencies are unlikely. Check isolated contacts too.
    start = None
    for a, b in zip(cuts, cuts[1:]):
        if exact((a + b) / 2) <= 0:
            if start is None:
                start = a
        elif start is not None:
            return start, a
        elif abs(exact(a)) <= 1e-13:
            return a, a
    if start is not None:
        return start, 6.0
    return (6.0, 6.0) if abs(exact(6.0)) <= 1e-13 else (None, None)


def first_contact(ctrl, lo, hi):
    """First nonpositive point of a Bernstein cubic, via de Casteljau."""
    if min(ctrl) > 0:
        return None
    a, b, c, d = ctrl
    if a <= 0 or hi - lo <= 1e-12:
        return lo
    p, q, r = (a+b)/2, (b+c)/2, (c+d)/2
    s, t = (p+q)/2, (q+r)/2
    m, mid = (s+t)/2, (lo+hi)/2
    left = first_contact((a, p, s, m), lo, mid)
    return left if left is not None else first_contact((m, t, r, d), mid, hi)


def interpolate(nodes, x, y, z):
    # Node order is 000, 001, 010, 011, 100, 101, 110, 111.
    return math.fsum(v * wx * wy * wz for v, (wx, wy, wz) in
                     zip(nodes, itertools.product((1-x, x), (1-y, y), (1-z, z))))


def roots(base, slope, cell):
    cuts = {0.0, 6.0}
    for origin, speed in zip(base, slope):
        low, high = sorted((origin, origin + 6 * speed))
        for k in range(math.floor(low) + 1, math.ceil(high)):
            cut = (k - origin) / speed
            if 0 < cut < 6:
                cuts.add(cut)
    cuts = sorted(cuts)
    hit_eps = None
    for lo, hi in zip(cuts, cuts[1:]):
        key, nodes = cell((lo + hi) / 2)
        if min(nodes) > EPS:
            continue
        ends = [(p + v * lo - k, p + v * hi - k)
                for p, v, k in zip(base, slope, key)]
        # Multi-affinity gives the cubic's control values via mixed endpoints.
        a, b, c, d, e, f, g, i = [interpolate(nodes, *pt)
                                   for pt in itertools.product(*ends)]
        ctrl = (a, (b+c+e)/3, (d+f+g)/3, i)
        if hit_eps is None:
            hit_eps = first_contact(tuple(x - EPS for x in ctrl), lo, hi)
        hit_zero = first_contact(ctrl, lo, hi)
        if hit_zero is not None:
            return hit_zero, hit_eps
    return None, hit_eps


def recompute(scene, condition, pixel):
    h, ratio, phase, angle = condition
    width, offset = h * ratio, PHASES[phase]
    u, v = PIXELS[pixel]
    s, c = math.sin(math.radians(angle)), math.cos(math.radians(angle))
    y0, z0 = v*c - 3*s, v*s + 3*c
    base = tuple((u*x + y0*y + z0*z) / h - off
                 for x, y, z, off in zip(X, Y, Z, offset))
    slope = tuple((s*y - c*z) / h for y, z in zip(Y, Z))
    cache = {}

    def exact(t):
        return distance(scene, width, u, y0 + t*s, z0 - t*c)

    def sample(i, j, k):
        if (i, j, k) not in cache:
            world = tuple(h*(a+b) for a, b in zip((i, j, k), offset))
            local = (math.fsum(w*e for w, e in zip(world, axis)) for axis in (X, Y, Z))
            cache[i, j, k] = distance(scene, width, *local)
        return cache[i, j, k]

    def cell(t):
        key = tuple(math.floor(o + d*t) for o, d in zip(base, slope))
        nodes = tuple(sample(i, j, k) for i, j, k in
                      itertools.product(*[(a, a+1) for a in key]))
        return key, nodes

    def grid(t):
        key, nodes = cell(t)
        return interpolate(nodes, *(o + d*t - k for o, d, k in zip(base, slope, key)))

    def march(method):
        t = 0.0
        bound = math.sqrt(3) * h / 2
        for _ in range(512):
            if t > 6:
                break
            if method == "exact":
                value = exact(t)
            else:
                value = grid(t)
                if method == "guard":
                    value = value - bound if value > 2*bound + EPS else exact(t)
            if value <= EPS:
                return t
            t += value / math.sqrt(3) if method == "divided" else value
        return None

    material = geometry(scene, width, u, y0, z0, s, -c, exact)
    surface = roots(base, slope, cell)
    methods = tuple(march(method) for method in ("exact", "unit", "divided", "guard"))
    return material + surface + methods


def verify(path):
    rng = uniforms(SEED ^ 2)
    targeted = dict(false_grid=0, missed_grid=0, epsilon_only=0, late_unit=0)
    sampled = checked = rows = 0
    max_diff = 0.0
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        data = csv.reader(stream)
        names = next(data, [])
        if len(set(names)) != len(names):
            raise ValueError(f"{path}: duplicate CSV column")
        col = {name: i for i, name in enumerate(names)}
        missing = set(("scene", "h", "ratio", "phase", "angle", "x", "y") + DEPTHS) - col.keys()
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in data:
            block, pixel = divmod(rows, N*N)
            rows += 1
            where = f"{path}:{rows+1}"
            if len(row) != len(names) or block >= len(CONDITIONS):
                raise ValueError(f"{where}: wrong column count or extra row")
            if rows == 1:
                scene = row[col["scene"]]
                if scene not in ("plate", "ring"):
                    raise ValueError(f"{where}: expected plate or ring, got {scene!r}")
            if pixel == 0:
                chosen = set()
                while len(chosen) < 4:
                    chosen.add(int(next(rng) * N*N))
            expected = CONDITIONS[block]
            if (row[col["scene"]] != scene or int(row[col["x"]]) != pixel % N or
                    int(row[col["y"]]) != pixel // N or
                    (float(row[col["h"]]), float(row[col["ratio"]]),
                     int(row[col["phase"]]), int(row[col["angle"]])) != expected):
                raise ValueError(f"{where}: wrong condition or pixel, expected "
                                 f"{scene}, {expected}, x={pixel%N}, y={pixel//N}")
            gt, end = row[col["true_t"]], row[col["true_end"]]
            grid, unit = row[col["grid_t"]], row[col["unit_t"]]
            flags = (not gt and grid, grid and not unit, not grid and row[col["eps_t"]],
                     targeted["late_unit"] < 3 and unit and end and float(unit) > float(end) + TOL)
            check = pixel in chosen
            sampled += int(check)
            for key, flag in zip(targeted, flags):
                if flag and targeted[key] < 3:
                    targeted[key] += 1
                    check = True
            if not check:
                continue
            checked += 1
            for key, value in zip(DEPTHS, recompute(scene, expected, pixel)):
                raw = row[col[key]]
                got = float(raw) if raw else None
                if value is None and got is None:
                    continue
                if value is None or got is None or not math.isclose(
                        value, got, rel_tol=0, abs_tol=TOL):
                    raise ValueError(f"{where}: {scene}, {expected}, pixel {pixel}, "
                                     f"{key}: CSV {got}, independent result {value}")
                max_diff = max(max_diff, abs(value - got))
    if rows != len(CONDITIONS) * N*N:
        raise ValueError(f"{path}: expected {len(CONDITIONS)*N*N} rows, got {rows}")
    events = ", ".join(f"{key}={count}" for key, count in targeted.items())
    print(f"{scene}: verified {checked} distinct rays ({sampled} seeded + "
          f"{checked-sampled} additional), {rows} ordered rows, "
          f"max absolute depth difference {max_diff:.3g}. Targeted flags: {events}.")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python3 tools/independent.py results/plate.csv.gz "
                         "[results/ring.csv.gz]")
    for filename in sys.argv[1:]:
        verify(Path(filename))

