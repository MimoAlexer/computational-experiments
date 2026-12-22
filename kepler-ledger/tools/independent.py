#!/usr/bin/env python3
"""Independent, read-only audit of the Kepler ledger. Only Python's stdlib is needed.

Usage: python3 tools/independent.py OUTPUT_DIR
The spot integrations use complex numbers, an independent eccentric-anomaly
solver, and explicit winding counts. No Rust implementation or output is used
to construct their expected values. Comparisons use numerical tolerances.
"""
import cmath
import csv
import itertools
import math
import sys
from pathlib import Path

P = 2.0 * math.pi
ARMS = ("work", "step")
METHODS = ("explicit", "symplectic", "verlet", "rk4")
ECC = (0.0, 0.3, 0.6, 0.8)
LEVELS = (128, 256, 512, 1024)
HORIZONS = (1, 10, 100, 1000)
REFINE = (64, 128, 256, 512, 1024, 2048)
STATE = ("x", "y", "vx", "vy")
SCORES = ("phase_rms", "phase_end", "phase_max", "pos_end",
          "energy_end", "energy_max", "angular_end", "angular_max")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(have, want, limit, label):
    delta = abs(have - want)
    require(delta <= limit, f"{label}: got {have}, expected {want}, tolerance {limit}")
    return delta


def exact(e, mean):
    """Return complex position and velocity, plus unwrapped angle in turns."""
    if e == 0.0:
        z = cmath.exp(1j * mean)
        return z, 1j * z, mean / P
    # Newton on a reduced argument, safeguarded by a root bracket.
    # E - M = e sin(E) puts E in [M-e,M+e].
    m = math.remainder(mean, P)
    lo, hi, u = m - e, m + e, m
    for _ in range(60):
        f = u - m - e * math.sin(u)
        if abs(f) <= 1e-15:
            break
        if f < 0:
            lo = u
        else:
            hi = u
        new = u - f / (1 - e * math.cos(u))
        u = new if lo < new < hi else 0.5 * (lo + hi)
    close(u - e * math.sin(u), m, 2e-15, "independent Kepler residual")
    a, b = math.cos(u), math.sin(u)
    root = math.sqrt((1 - e) * (1 + e))
    z = complex(a - e, root * b)
    v = complex(-b, root * a) / (1 - e * a)
    # True minus eccentric anomaly, continuous across the negative real axis.
    beta = e / (1 + root)
    angle = mean - m + u + 2 * math.atan2(beta * b, 1 - beta * a)
    return z, v, angle / P


def force(z):
    return -z / abs(z) ** 3


def advance(method, z, v, h):
    """Direct formulas. Verlet deliberately recomputes its two endpoint forces."""
    a = force(z)
    if method == "explicit":
        return z + h * v, v + h * a
    if method == "symplectic":
        w = v + h * a
        return z + h * w, w
    if method == "verlet":
        q = z + h * v + (h * h / 2) * a
        return q, v + (h / 2) * (a + force(q))
    require(method == "rk4", f"unknown method {method}")
    v2 = v + h * a / 2
    a2 = force(z + h * v / 2)
    v3 = v + h * a2 / 2
    a3 = force(z + h * v2 / 2)
    v4 = v + h * a3
    a4 = force(z + h * v3)
    return (z + (h / 6) * (v + 2 * (v2 + v3) + v4),
            v + (h / 6) * (a + 2 * (a2 + a3) + a4))


def interpolate(z0, v0, z1, v1, h, u):
    # Cubic in Horner form, u in [0,1]. Also works with scalar input.
    d = z1 - z0
    c2 = 3 * d - h * (2 * v0 + v1)
    c3 = h * (v0 + v1) - 2 * d
    return z0 + u * (h * v0 + u * (c2 + u * c3))


def crossing(method, n):
    """Locate the first descending negative-x crossing independently."""
    z, v, _ = exact(0.3, P / 8)
    h = P / n
    for i in range(n):
        q, w = advance(method, z, v, h)
        if z.imag > 0 >= q.imag and q.real < 0:
            lo, hi = 0.0, 1.0
            for _ in range(55):
                u = (lo + hi) / 2
                if interpolate(z, v, q, w, h, u).imag > 0:
                    lo = u
                else:
                    hi = u
            return (i + (lo + hi) / 2) * h
        z, v = q, w
    raise ValueError(f"No crossing for {method}, n={n}")


def convergence(method, n):
    z, v, _ = exact(0.3, P / 8)
    q, w, _ = exact(0.3, P / 8 + 2.3)
    for _ in range(n):
        z, v = advance(method, z, v, 2.3 / n)
    error = math.hypot(abs(z - q), abs(v - w))
    t = crossing(method, n)
    return z.real, z.imag, v.real, v.imag, error, t, t - 3 * P / 8


def allocation(arm, method, b, t):
    n = b * t
    if arm == "work":
        if method == "verlet":
            n -= 1
        if method == "rk4":
            n //= 4
    return n, (4 * n if method == "rk4" else n + int(method == "verlet")), P * t / n


def invariants(z, v, e):
    # Signed relative energy, signed relative angular momentum.
    return (1 + abs(v) ** 2 - 2 / abs(z),
            (z.conjugate() * v).imag / math.sqrt(1 - e * e) - 1)


def replay(arm, method, e, k, b, t):
    """Recompute an expected successful trajectory with explicit winding count."""
    n, _, h = allocation(arm, method, b, t)
    initial = P * k / 8
    z, v, start = exact(e, initial)
    z0 = z
    revolutions = round(start - cmath.phase(z) / P)
    emax = lmax = 0.
    errors = []
    samples = 32 * t
    for i in range(1, n + 1):
        q, w = advance(method, z, v, h)
        en, ang = invariants(q, w, e)
        emax, lmax = max(emax, abs(en)), max(lmax, abs(ang))
        # Each step has at most one sample in these spot checks. Use integer
        # arithmetic to decide exactly which endpoint owns an on-grid sample.
        j = i * samples // n
        require(j - len(errors) in (0, 1), "unexpected sample schedule")
        if j > len(errors):
            u = (j * n - (i - 1) * samples) / samples
            point = q if u == 1 else interpolate(z, v, q, w, h, u)
            phi = cmath.phase(point) / P
            turns = revolutions + round(cmath.phase(z) / P - phi)
            reference = exact(e, initial + j * P / 32)[2]
            errors.append(turns + phi - reference)
        revolutions += round((cmath.phase(z) - cmath.phase(q)) / P)
        z, v = q, w
    require(len(errors) == samples, "missing phase observations")
    rms = math.sqrt(math.fsum(x * x for x in errors) / samples)
    return (z.real, z.imag, v.real, v.imag, rms, errors[-1],
            max(map(abs, errors)), abs(z - z0), en, emax, ang, lmax)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        for i, row in enumerate(csv.DictReader(f), 2):
            require(None not in row and None not in row.values(),
                    f"Malformed field count in {path.name}, line {i}")
            yield row


def check_runs(path):
    pending = set(itertools.product(ARMS, METHODS, ECC, range(8), LEVELS, HORIZONS))
    successes = spots = 0
    max_spot = max_phase = max_endpoint = 0.
    for row in read(path):
        arm, method = row["arm"], row["method"]
        e, k, b, t = float(row["e"]), int(row["k"]), int(row["b"]), int(row["t"])
        key = arm, method, e, k, b, t
        require(key in pending, f"Duplicate or unexpected design cell {key}")
        pending.remove(key)
        n, count, h = allocation(arm, method, b, t)
        steps, calls = int(row["steps"]), int(row["calls"])
        require((int(row["steps_planned"]), int(row["calls_planned"])) == (n, count),
                f"Wrong planned work {key}")
        require(0 <= steps <= n and 0 <= calls <= count, f"Actual work out of range {key}")
        actual = 4 * steps if method == "rk4" else steps + int(method == "verlet")
        require(calls == actual, f"Actual force accounting {key}")
        close(float(row["h"]), h, 3e-15, f"step size {key}")
        close(float(row["stop_periods"]), t * steps / n, 1e-11, f"stop time {key}")
        spot = b == 512 and t in (1, 10) and (e, k) in ((0., 0), (0.3, 1))
        if row["status"] != "ok":
            require(row["status"] and not spot, f"Unexpected status for {key}")
            require(all(row[field] == "" for field in SCORES), f"Scored failed run {key}")
            continue
        successes += 1
        require((steps, calls) == (n, count), f"Wrong completed work {key}")
        values = {name: float(row[name]) for name in STATE + SCORES}
        require(all(map(math.isfinite, values.values())), f"Non-finite result {key}")
        z = complex(values["x"], values["y"])
        v = complex(values["vx"], values["vy"])
        z0 = exact(e, k * P / 8)[0]
        en, ang = invariants(z, v, e)
        require(en < 1 and ang > -1, f"Invalid final binding or orientation {key}")
        for field, value in (("energy_end", en), ("angular_end", ang), ("pos_end", abs(z - z0))):
            delta = close(values[field], value, 2e-11, f"{field} {key}")
            max_endpoint = max(max_endpoint, delta)
        # At integer returns polar phase must match the endpoint direction
        # modulo one turn. The independent replay tests the winding itself.
        wrapped = cmath.phase(z / z0) / P
        diff = math.remainder(values["phase_end"] - wrapped, 1.)
        max_endpoint = max(max_endpoint, close(diff, 0, 2e-11, f"phase congruence {key}"))
        for field in ("phase", "energy", "angular"):
            require(values[field + "_max"] + 1e-13 >= abs(values[field + "_end"]),
                    f"Peak below endpoint for {field} {key}")
        require(0 <= values["phase_rms"] <= values["phase_max"] + 1e-13 and
                values["phase_rms"] * math.sqrt(32 * t) + 1e-13 >= values["phase_max"],
                f"Invalid RMS {key}")
        if spot:
            spots += 1
            for field, want in zip(STATE + SCORES, replay(*key)):
                # Phase and invariant tolerances resolve the smallest sampled RK4
                # errors. Position/velocity tolerate slightly amplified phase noise.
                limit = 2e-11 if field in STATE + ("pos_end",) else 3e-12
                delta = close(values[field], want, limit, f"replay {field} {key}")
                max_spot = max(max_spot, delta)
                if field.startswith("phase_"):
                    max_phase = max(max_phase, delta)
    require(not pending and spots == 32, f"Missing {len(pending)} cells, {spots} replays")
    print(f"Grid and work: 4096 cells, {successes} complete, {4096 - successes} stopped")
    print(f"Endpoint identities: max absolute discrepancy {max_endpoint:.3e}")
    print(f"Independent replays: {spots}, max |difference| {max_spot:.3e}, "
          f"max phase discrepancy {max_phase:.3e} turns")


def check_convergence(path):
    pending = set(itertools.product(METHODS, REFINE))
    max_state = max_time = 0.
    errs = {}
    for row in read(path):
        method, n = row["method"], int(row["n"])
        key = method, n
        require(key in pending, f"Duplicate or unexpected refinement {key}")
        pending.remove(key)
        fields = STATE + ("state_error", "event_time", "event_error")
        for field, want in zip(fields, convergence(*key)):
            delta = close(float(row[field]), want, 5e-12, f"{field} {key}")
            if field.startswith("event"):
                max_time = max(max_time, delta)
            else:
                max_state = max(max_state, delta)
        close(float(row["event_time"]) - 3 * P / 8, float(row["event_error"]), 1e-14,
              f"signed event error {key}")
        errs[key] = float(row["state_error"])
    require(not pending, f"Missing {len(pending)} convergence checks")
    print(f"24 off-grid and crossing checks: max state discrepancy {max_state:.3e}, "
          f"max event discrepancy {max_time:.3e}")
    # Avoid the coarsest pair and roundoff contamination at the finest RK4 level.
    for method, expected in zip(METHODS, (1, 1, 2, 4)):
        order = math.log2(errs[method, 128] / errs[method, 512]) / 2
        close(order, expected, 0.17, f"state convergence {method}")
        print(f"State order {method} (128 to 512): {order:.3f}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python3 tools/independent.py OUTPUT_DIR")
    directory = Path(sys.argv[1])
    check_runs(directory / "runs.csv")
    check_convergence(directory / "checks.csv")
    print("Independent audit passed")
