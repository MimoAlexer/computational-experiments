"""Audit the full trial CSV and replay selected noise records from their seeds."""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.fft import rfft
from scipy.signal.windows import get_window
from scipy.stats import binomtest

CAL, TEST, RANK = 19999, 12000, 19800
COUNTS = {'cal': CAL, 'test': TEST}
NAMES = ('rectangular', 'hann', 'blackman')
CELLS = [(n, mode, w) for n in (512, 1024, 2048) for mode in ('hz', 'bins')
         if n != 512 or mode == 'hz' for w in NAMES]
SEEDS = {'cal': 0xA17E202612190001, 'test': 0xA17E202612190002}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def records(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def key(row):
    return int(row['n']), row['gap_mode'], row['window']


def check_raw(folder):
    """Arrays indexed by (split, cell), then by score type and trial ID."""
    raw = {(split, cell): np.empty((2 if split == 'cal' else 4, count))
           for split, count in COUNTS.items() for cell in CELLS}
    with (folder / 'trials.csv').open(newline='', encoding='utf-8') as src:
        rows = csv.reader(src)
        header = 'split,trial,n,gap_mode,window,noise,weak,strong,both'.split(',')
        require(next(rows) == header, 'trial schema')
        for split, count in COUNTS.items():
            for i in range(count):
                for cell in CELLS:
                    r = next(rows)
                    require(len(r) == 9 and r[0] == split and int(r[1]) == i and
                            (int(r[2]), r[3], r[4]) == cell, f'bad row {split}/{i}/{cell}')
                    if split == 'cal':
                        require(r[6] == r[8] == '', 'unexpected calibration alternative')
                        values = (r[5], r[7])
                    else:
                        values = r[5:]
                    raw[split, cell][:, i] = values
        require(next(rows, None) is None, 'trailing data')
    for (split, cell), arr in raw.items():
        n, mode, w = cell
        require(np.isfinite(arr).all() and np.all(arr >= 0.), (split, cell))
        if mode == 'bins':
            selected = slice(0, 1 if split == 'cal' else 2)
            require(np.array_equal(arr[selected], raw[split, (n, 'hz', w)][selected]),
                    f'control changed target-only samples: {cell}')
    return raw


def check_statistics(folder, raw):
    sums = records(folder / 'summary.csv')
    rates = records(folder / 'rates.csv')
    by_key = {(key(r), r['metric']): r for r in rates}
    require([key(r) for r in sums] == CELLS, 'missing or duplicate summary row')
    require(len(rates) == len(by_key) == 6 * len(CELLS), 'incorrect rate rows')
    for r in sums:
        cell = key(r)
        tn, ts = np.sort(raw['cal', cell], axis=1)[:, RANK-1]
        require(tn == float(r['t_noise']) and ts == float(r['t_strong']), f'rank {cell}')
        n, w, s, b = raw['test', cell]
        events = dict(p_noise=n > tn, p_weak=w > tn, p_false_naive=s > tn,
                      p_hit_naive=b > tn, p_false_matched=s > ts, p_hit_matched=b > ts)
        for metric, mask in events.items():
            x = by_key[cell, metric]
            hits = int(mask.sum())
            require(int(x['hits']) == hits and int(x['trials']) == TEST, (cell, metric))
            require(float(x['rate']) == float(r[metric]) == hits/TEST, (cell, metric))
            reference = binomtest(hits, TEST).proportion_ci(method='wilson')
            require(max(abs(float(x[k])-v) for k, v in zip(('low95', 'high95'), reference))
                    < 1e-12, f'Wilson {cell}/{metric}')
    print(f"Count audit PASS: {len(CELLS)*(CAL+TEST):,} trial rows, "
          f"{2*len(CELLS)} fitted thresholds, {len(rates)} rates and Wilson intervals.")


def replay(seed, ident):
    """Jump directly to the trial's first uniform and reconstruct its whole record."""
    step, mask = 0x9E3779B97F4A7C15, (1 << 64) - 1
    state = (seed + ident * 2050 * step) & mask
    def uniform():
        nonlocal state
        state = (state + step) & mask
        z = ((state ^ (state >> 30)) * 0xBF58476D1CE4E5B9) & mask
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
        return (((z ^ (z >> 31)) >> 12) + 0.5) / (1 << 52)
    u = np.fromiter((uniform() for _ in range(2050)), float)
    radius = np.sqrt(-2 * np.log(u[2::2])) * 0.1
    noise = radius * np.exp(2j * np.pi * u[3::2])
    return noise.view(np.float64), 2*np.pi*u[0], 2*np.pi*u[1]


def weights(n, w):
    return get_window('boxcar' if w == 'rectangular' else w, n, fftbins=True)


def check_fft(folder, raw):
    errors = []
    for split, count in COUNTS.items():
        for i in (0, 7, 1001, count-1):
            x, phi, psi = replay(SEEDS[split], i)
            for cell in CELLS:
                n, mode, w = cell
                dt = 2*np.pi*np.arange(n)/4096
                gap = 32/3 if mode == 'hz' else 4096*4/(3*n)
                strong = np.cos((1024-gap)*dt+phi)
                weak = 0.02*np.cos(1024*dt+psi)
                noise = x[:n]
                samples = [noise, noise+strong] if split == 'cal' else [
                    noise, noise+weak, noise+strong, noise+strong+weak]
                window = weights(n, w)
                ref = 2*abs(rfft(np.asarray(samples)*window)[:, n//4])/window.sum()
                errors.extend(abs(ref - raw[split, cell][:, i]))
    require(max(errors) < 1e-10, f'FFT on actual noise draws: {max(errors)}')
    print(f"Seed replay PASS: {len(errors)} scores, maximum absolute error {max(errors):.3g}.")

    spectra = records(folder / 'spectra.csv')
    require(len(spectra) == 9*385, 'spectrum length')
    max_err = 0.
    for n, mode, w in CELLS:
        if mode != 'hz':
            continue
        j = np.arange(n)
        window = weights(n, w)
        x = np.cos(2*np.pi*(1024-32/3)*j/4096)*window
        values = [r for r in spectra if int(r['n']) == n and r['window'] == w]
        hz = np.array([float(r['hz']) for r in values])
        require(np.array_equal(hz, np.arange(992*8, 1040*8+1)/8), 'spectrum grid')
        for multiplier, column in ((1, 'native'), (4, 'pad4'), (8, 'pad8')):
            native = hz*n*multiplier/4096
            flag = np.array([int(r[column]) for r in values])
            require(np.array_equal(flag, native == np.floor(native)), 'frequency grid flag')
        high = 2*abs(rfft(x, n=32768))/window.sum()
        scores = [float(r['amplitude']) for r in values]
        max_err = max(max_err, max(abs(high[(hz*8).astype(int)] - scores)))
    require(max_err < 1e-10, 'spectrum FFT')
    print(f"Spectrum audit PASS: {len(spectra)} points, maximum absolute error {max_err:.3g}.")


def audit(folder):
    raw = check_raw(folder)
    check_statistics(folder, raw)
    check_fft(folder, raw)
    return raw


if __name__ == '__main__':
    import sys
    audit(Path(sys.argv[1]))
