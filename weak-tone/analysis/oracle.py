#!/usr/bin/env python3
"""Independent finite-record check. Usage: python3 analysis/oracle.py DATA_DIR OUTPUT_DIR

No RNG or Rust code is used. At the target bin, the two noise components
are independent Gaussians. Conditional on both phases the squared radius
in component-variance units is noncentral chi-square with two degrees of
freedom. Periodic trapezoidal quadrature averages over the unknown phases.
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.fft import rfft
from scipy.optimize import brentq
from scipy.signal.windows import get_window
from scipy.stats import ncx2

FS, TARGET, SIGMA, WEAK = 4096.0, 1024.0, 0.1, 0.02
CAL, TEST = 19999, 12000
COEFFS = {
    "rectangular": (1.0,),
    "hann": (0.5, -0.5),
    "blackman": (0.42, -0.5, 0.08),
}
CELLS = {(n, mode, win) for n in (512, 1024, 2048)
         for mode in ("hz", "bins") if mode == "hz" or n != 512 for win in COEFFS}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def kernel(n, x):
    """N-normalized geometric sum of exp(-2 pi i x j / N), in DFT bins."""
    x = math.remainder(x, n)
    if x == round(x):
        return float(x == 0)
    return np.exp(-1j * np.pi * x * (1 - 1/n)) * np.sinc(x) / np.sinc(x/n)


def response(n, x, a):
    """Coherent-gain-normalized transform of a periodic cosine window."""
    return kernel(n, x) + sum(
        c * (kernel(n, x - m) + kernel(n, x + m)) / (2 * a[0])
        for m, c in enumerate(a[1:], start=1)
    )


def fft_check(n, window, gap, pos, image, gain, enbw):
    """Independent SciPy windows and sampled real tones, with and without padding."""
    w = get_window("boxcar" if window == "rectangular" else window, n, fftbins=True)
    j = np.arange(n)
    t = 2 * np.pi * j / FS
    errors = [abs(np.mean(w) - gain), abs(n * (w @ w) / w.sum()**2 - enbw)]
    # The quadrature axes here use disjoint sets of samples with equal energy.
    errors.append(abs((w**2 @ (-1.)**j) / (w @ w)))
    quadratures = []
    for strong, weak, phi, psi in [(0, 1, 0, 0.71), (1, 0, 0, 0), (1, 0, np.pi/2, 0),
                                   (1, 0, 1.17, 0), (1, WEAK, 2.73, -0.86)]:
        x = strong * np.cos((TARGET - gap) * t + phi) + weak * np.cos(TARGET * t + psi)
        z = np.exp(1j * phi)
        expected = strong * (pos*z + image*z.conjugate()) + weak * np.exp(1j*psi)
        raw = 2 * rfft(x*w) / w.sum()
        padded = 2 * rfft(x*w, n=8*n) / w.sum()
        if weak == 0 and phi in (0, np.pi/2):
            quadratures.append(abs(raw[n//4]))
        errors += [abs(raw[n//4] - expected), abs(padded[2*n] - expected),
                   np.max(np.abs(raw - padded[::8]))]
    # Phase averaging of a real cosine uses the mean power of its two axes.
    fft_rms = math.hypot(*quadratures) / math.sqrt(2)
    errors.append(abs(fft_rms - math.hypot(abs(pos), abs(image))))
    return max(errors)


def noise_quantile(scale):
    return scale * math.sqrt(2 * math.log(100))


def predict(pos, image, scale, tn, ts, points):
    phase = np.exp(2j * np.pi * np.arange(points) / points)
    # The strong phasor includes the conjugate image of the real cosine.
    strong = np.abs(pos * phase + image * phase.conj())
    # Relative weak phase is uniform conditional on the strong phasor.
    both = np.abs(strong[:, None] + WEAK * phase[None, :])

    def tail(t, radius):
        return float(np.mean(ncx2.sf((t/scale)**2, 2, (radius/scale)**2)))

    tn0 = noise_quantile(scale)
    ts0 = brentq(lambda t: tail(t, strong) - 0.01, 0, max(strong) + 12*scale,
                 xtol=1e-14)
    rates = {
        "p_noise": math.exp(-0.5 * (tn/scale)**2),
        "p_weak": tail(tn, WEAK),
        "p_false_naive": tail(tn, strong),
        "p_hit_naive": tail(tn, both),
        "p_false_matched": tail(ts, strong),
        "p_hit_matched": tail(ts, both),
    }
    ideal = {
        "p_weak_ideal": tail(tn0, WEAK),
        "p_hit_matched_ideal": tail(ts0, both),
    }
    return rates, ideal, tn0, ts0


def check(row, key):
    n, mode, win = key
    a = COEFFS[win]
    gap = 32/3 if mode == "hz" else (4/3) * FS/n
    d = gap * n/FS
    gain = a[0]
    enbw = 1 + sum(c*c for c in a[1:]) / (2 * gain**2)
    scale = SIGMA * math.sqrt(2 * enbw / n)
    pos = response(n, d, a)
    image = response(n, n/2 - d, a)
    rms = math.hypot(abs(pos), abs(image))
    geometry = dict(gap_hz=gap, gap_bins=d, gain=gain, enbw=enbw, leak_rms=rms)
    require((int(row["cal_n"]), int(row["test_n"])) == (CAL, TEST), f"{key} counts")
    for k, value in geometry.items():
        require(abs(float(row[k]) - value) <= 1e-10, f"{key} {k} expected {value}")

    fft_err = fft_check(n, win, gap, pos, image, gain, enbw)
    require(fft_err <= 1e-10, f"{key} FFT or window error {fft_err}")
    tn, ts = float(row["t_noise"]), float(row["t_strong"])
    require(0 < tn < math.inf and 0 < ts < math.inf, f"{key} invalid threshold")
    tn0 = noise_quantile(scale)
    require(abs(tn/tn0 - 1) <= 0.05, f"{key} noise threshold {tn} vs {tn0}")
    # Reject plainly impossible input before asking SciPy for extreme tails.
    require(scale <= ts <= abs(pos) + abs(image) + 12*scale, f"{key} implausible Ts")
    rates, ideal, _, ts0 = predict(pos, image, scale, tn, ts, 128)
    coarse, coarse_ideal, _, _ = predict(pos, image, scale, tn, ts, 64)
    delta = [abs(p - coarse[k]) for k, p in rates.items()]
    delta.extend(abs(p - coarse_ideal[k]) for k, p in ideal.items())
    require(max(delta) <= 1e-6, f"{key} quadrature error {max(delta)}")
    for k in ("p_noise", "p_false_matched"):
        require(0.005 <= rates[k] <= 0.015, f"{key} true null {k} = {rates[k]}")
        require(0.004 <= float(row[k]) <= 0.016, f"{key} held-out {k} = {row[k]}")
    errors = []
    for k, p in rates.items():
        empirical = float(row[k])
        err = abs(empirical - p)
        tol = 6 * math.sqrt(p * (1-p) / TEST) + 2/TEST
        require(0 <= empirical <= 1 and err <= tol,
                f"{key} {k} observed {empirical} vs {p}, bound {tol}")
        errors.append(err)
    return dict(n=n, gap_mode=mode, window=win, **geometry, positive_amp=abs(pos),
                image_amp=abs(image), noise_scale=scale, t_noise_ideal=tn0,
                t_strong_ideal=ts0, **rates, **ideal, fft_abs_max=fft_err,
                quad_abs_max=max(delta), rate_abs_max=max(errors))


def verify(source):
    with source.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    keys = [(int(r["n"]), r["gap_mode"], r["window"]) for r in rows]
    require(len(keys) == len(CELLS) and set(keys) == CELLS, "missing or repeated design cell")
    checked = [check(r, key) for r, key in zip(rows, keys)]
    worst = max(abs(float(r["t_noise"]) / c["t_noise_ideal"] - 1)
                for r, c in zip(rows, checked))
    null = [c[k] for c in checked for k in ("p_noise", "p_false_matched")]
    maxima = " ".join(f"{k}={max(c[k] for c in checked):.3g}"
                      for k in ("fft_abs_max", "quad_abs_max", "rate_abs_max"))
    print(f"Oracle PASS: {len(keys)} cells, {6*len(keys)} held-out rates. {maxima}")
    print(f"Noise threshold max relative error={worst:.3%}. "
          f"True null probabilities at fitted thresholds={min(null):.3%} to {max(null):.3%}.")
    return checked


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    results = verify(args.data_dir / "summary.csv")
    with (args.output_dir / "oracle.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)

