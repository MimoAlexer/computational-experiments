"""Independent NumPy audit. Run e.g. python3 scripts/verify.py out/main.

All samples in frames/manifest.csv are checked, including every reduced pixel.
No Rust modules or intermediate FFT buffers are used. The unsampled CSV rows
receive algebraic checks only. All light values use U = 255 * relative light.
"""
import csv
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np


def index_csv(path, *keys):
    result = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[k] for k in keys)
            if key in result:
                raise ValueError(f"{path}: duplicate row {key}")
            result[key] = row
    if not result:
        raise ValueError(f"{path}: empty table")
    return result


def frame(path, dtype, side):
    if path.stat().st_size != side * side * np.dtype(dtype).itemsize:
        raise ValueError(f"Wrong byte count in {path}")
    a = np.fromfile(path, dtype=dtype).reshape(side, side).astype(np.float64)
    if not np.isfinite(a).all() or a.min() < 0 or a.max() > 255:
        raise ValueError(f"Out-of-range or nonfinite values in {path}")
    return a


def decode(q, pipe):
    if pipe == "linear":
        return q
    if pipe != "srgb":
        raise ValueError(pipe)
    s = q / 255
    return 255 * np.where(s <= 0.04045, s / 12.92,
                          ((s + 0.055) / 1.055) ** 2.4)


def encode(light, pipe):
    if pipe == "linear":
        return light
    if pipe != "srgb":
        raise ValueError(pipe)
    x = light / 255
    return 255 * np.where(x <= 0.0031308, 12.92 * x,
                          1.055 * x ** (1 / 2.4) - 0.055)


def box(a):
    h, w = a.shape
    return a.reshape(h // 2, 2, w // 2, 2).mean(axis=(1, 3))


def block_analysis(native_q, reduced, pipe):
    # Sort each group independently to classify every orientation of a 2:2 split.
    a, b, c, d = np.sort(np.stack([native_q[i::2, j::2]
                                   for i in range(2) for j in range(2)]), axis=0)
    balanced = (a == b) & (c == d) & (c == a + 1)
    z = encode(reduced, pipe)
    if pipe == "srgb":
        # Within the straight toe, mean code is exact in quarter-code units.
        z = np.where(d <= 10, (a + b + c + d) / 4, z)
    rounded = np.floor(z + 0.5).clip(0, 255)
    change = rounded - z
    stats = dict(blocks=z.size, balanced=int(balanced.sum()),
                 up_balanced=int((balanced & (rounded == c)).sum()),
                 delta_balanced=change[balanced].sum() / z.size,
                 delta_other=change[~balanced].sum() / z.size,
                 delta_total=change.mean(),
                 exact_half=int(np.count_nonzero(z - np.floor(z) == 0.5)),
                 even_delta_total=(np.rint(z) - z).mean())
    return z, rounded, stats


@lru_cache(None)
def grids(n):
    f = np.fft.fftfreq(n)
    r2 = f[:, None] ** 2 + f[None, :] ** 2
    w = np.hanning(n + 1)[:-1]  # periodic, not symmetric
    return ((r2 > 0) & (r2 <= 1 / 256),
            (r2 > 1 / 256) & (r2 <= 1 / 16),
            r2 > 1 / 16, (r2 > 0) & (r2 * n**2 <= 32**2), np.outer(w, w))


def measure(error, code_error):
    bias = error.mean()
    mse = np.mean(error**2)
    p = abs(np.fft.fft2(error - bias) / error.size)**2
    p[0, 0] = 0
    lo, md, hi, fixed, window = grids(len(error))
    low, mid, high = (p[mask].sum() for mask in (lo, md, hi))
    ac = low + mid + high
    np.testing.assert_allclose(bias**2 + ac, mse, atol=2e-13, rtol=2e-12)
    tapered = window * (error - np.average(error, weights=window))
    hann = abs(np.fft.fft2(tapered))**2 / (error.size * np.sum(window**2))
    return dict(bias=bias, mse=mse, low=low, mid=mid, high=high,
                fixed32=p[fixed].sum(), hann32=hann[fixed].sum(),
                peak=p.max() / ac if ac else 0.0,
                code_bias=code_error.mean(), code_mse=np.mean(code_error**2))


def controls():
    n = 16
    y, x = np.indices((n, n))
    a = ((7*x + 11*y + x*y) % 23 - 9) / 16
    # Direct 2-D DFT at every frequency, including DC and Nyquist.
    direct = np.array([[np.sum(a * np.exp(-2j*np.pi * (u*x + v*y) / n))
                        for u in range(n)] for v in range(n)])
    np.testing.assert_allclose(direct, np.fft.fft2(a), atol=2e-12, rtol=0)
    for z, name, value, peak in [
        (np.ones_like(x) * 3, "bias", 3, 0),
        (np.cos(2*np.pi*x/n), "low", 0.5, 0.5),
        (np.cos(2*np.pi*x/4), "mid", 0.5, 0.5),
        ((-1.0)**(x+y), "high", 1, 1),
    ]:
        m = measure(z, z)
        np.testing.assert_allclose([m[name], m["peak"]], [value, peak],
                                   atol=1e-13, rtol=0)
    # A Hann taper gives a cosine three bins per axis per lobe. At 32 cycles
    # the axial 32 bin lies on the circle, while its +/-1 transverse bins do not.
    for cycles, expected, hann in [(30, .5, .5), (32, .5, 11/36), (34, 0, 0)]:
        x = np.arange(128)
        z = np.tile(3 + np.cos(2*np.pi*x*cycles / 128), (128, 1))
        m = measure(z, z)
        np.testing.assert_allclose([m["fixed32"], m["hann32"]], [expected, hann],
                                   atol=1e-13, rtol=0)
    impulse = np.zeros((4, 4))
    impulse[1, 2] = 1
    np.testing.assert_array_equal(box(impulse), [[0, 0.25], [0, 0]])
    q = np.array([[8., 9., 11., 10.], [9., 8., 11., 11.]])
    for pipe in ("linear", "srgb"):
        codes = np.arange(256, dtype=float)
        np.testing.assert_allclose(encode(decode(codes, pipe), pipe), codes,
                                   atol=2e-13, rtol=0)
        _, rounded, stats = block_analysis(q, box(decode(q, pipe)), pipe)
        np.testing.assert_array_equal(rounded, [[9, 11]])
        np.testing.assert_array_equal([stats[k] for k in
                                      ("balanced", "up_balanced", "exact_half",
                                       "delta_balanced")], [1, 1, 1, .25])
        if pipe == "linear":
            np.testing.assert_array_equal([stats["delta_total"],
                                           stats["even_delta_total"]], [.375, -.125])


def close(a, b, detail):
    if not np.isclose(a, b, rtol=1e-10, atol=5e-11):
        raise AssertionError(f"{detail}: computed {a}, reported {b}")


def check_tables(scores, blocks):
    for (sid,), counts in blocks.items():
        native, box_row, recode = [scores[sid, s] for s in ("native", "box", "recode")]
        close(float(native["bias"]), float(box_row["bias"]), sid + " preserved bias")
        close(float(recode["code_bias"]) - float(box_row["code_bias"]),
              float(counts["delta_total"]), sid + " bias change")
        close(float(counts["delta_balanced"]) + float(counts["delta_other"]),
              float(counts["delta_total"]), sid + " block decomposition")
        if not (0 <= int(counts["up_balanced"]) <= int(counts["balanced"])
                <= int(counts["blocks"]) == 65536):
            raise AssertionError(f"{sid}: inconsistent block counts")
    if len(scores) != 3 * len(blocks):
        raise AssertionError("Unmatched table rows")
    for (sid, stage), row in scores.items():
        close(float(row["bias"])**2 + sum(float(row[k]) for k in ("low", "mid", "high")),
              float(row["mse"]), f"{sid} {stage} Parseval")


def main(root):
    controls()
    scores = index_csv(root / "metrics.csv", "id", "stage")
    blocks = index_csv(root / "blocks.csv", "id")
    manifest = index_csv(root / "frames" / "manifest.csv", "id")
    check_tables(scores, blocks)
    worst = defaultdict(float)
    for (sid,), sample in manifest.items():
        pipe = sample["pipe"]
        ref = frame(root / sample["ref_file"], "<f8", 512)
        q = frame(root / sample["code_file"], "u1", 512)
        expected = encode(ref, pipe)
        if np.max(abs(q - expected)) > 1 + 1e-10:
            raise AssertionError(f"{sid} has a nonadjacent quantized code")
        if sample["method"] == "nearest":
            np.testing.assert_array_equal(q, np.floor(expected + .5), err_msg=sid)
        light = decode(q, pipe)
        target = box(ref)
        reduced = box(light)
        z, rounded, stats = block_analysis(q, reduced, pipe)
        stored_box = frame(root / sample["box_file"], "<f8", 256)
        stored_q = frame(root / sample["recode_file"], "u1", 256)
        np.testing.assert_allclose(reduced, stored_box, atol=1e-12, rtol=0,
                                   err_msg=f"{sid} box")
        worst["box_sample"] = max(worst["box_sample"], np.max(abs(reduced - stored_box)))
        np.testing.assert_array_equal(rounded, stored_q, err_msg=f"{sid} recode")
        np.testing.assert_allclose((light-ref).mean(), (reduced-target).mean(),
                                   atol=1e-13, rtol=0)
        for name, actual in stats.items():
            reported = float(blocks[sid,][name])
            close(actual, reported, f"{sid} {name}")
            worst[name] = max(worst[name], abs(actual-reported))
        target_code = encode(target, pipe)
        for stage, err, code_err in [
            ("native", light-ref, q-expected),
            ("box", reduced-target, z-target_code),
            ("recode", decode(rounded, pipe)-target, rounded-target_code),
        ]:
            row = scores[sid, stage]
            if (row["method"], row["pipe"]) != (sample["method"], pipe):
                raise AssertionError(f"{sid} {stage}: metadata mismatch")
            for name, actual in measure(err, code_err).items():
                reported = float(row[name])
                close(actual, reported, f"{sid} {stage} {name}")
                worst[name] = max(worst[name], abs(actual-reported))
    n = len(manifest)
    print(f"PASS: {len(scores)} metric rows and {len(blocks)} block rows algebraically checked")
    print(f"Independent recomputation: {n} samples, {3*n} metric rows, "
          f"{65536*n} exact recoded pixels")
    print("Max absolute differences:", " ".join(
        f"{k}={v:.3g}" for k, v in sorted(worst.items())))


if __name__ == "__main__":
    main(Path(sys.argv[1]))

