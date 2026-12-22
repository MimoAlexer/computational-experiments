"""Execute the frozen comparisons after the raw-score audit and independent oracle."""
import argparse
import csv
from pathlib import Path

import numpy as np

from audit import CAL, RANK, TEST, audit
from oracle import verify

PLAN = [
    (512, 'neighbour', 'rectangular', 'blackman'),
    (1024, 'neighbour', 'blackman', 'hann'),
    (2048, 'neighbour', 'hann', 'rectangular'),
    (512, 'isolated', 'rectangular', 'hann'),
]
REPLICATES = 3999
MARGIN = 0.05


def table(path, rows):
    with path.open('w', encoding='utf-8', newline='') as dst:
        out = csv.DictWriter(dst, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def compare(raw, number, n, scene, left, right):
    col_cal, col_test = (1, 3) if scene == 'neighbour' else (0, 1)
    cal = [raw['cal', (n, 'hz', w)][col_cal] for w in (left, right)]
    test = [raw['test', (n, 'hz', w)][col_test] for w in (left, right)]
    rng = np.random.Generator(np.random.PCG64(2026121900 + number))
    fitted = [np.sort(v)[RANK-1] for v in cal]
    hits = [x > t for x, t in zip(test, fitted)]
    point = (int(hits[0].sum()) - int(hits[1].sum())) / TEST
    left_only = int((hits[0] & ~hits[1]).sum())
    right_only = int((hits[1] & ~hits[0]).sum())
    draws = []
    for draw in range(1, REPLICATES + 1):
        # Within a split each sampled index is shared across the two windows.
        # The threshold fit uses calibration data only.
        i = rng.integers(0, CAL, size=CAL)
        j = rng.integers(0, TEST, size=TEST)
        t = [np.partition(x[i], RANK-1)[RANK-1] for x in cal]
        a, b = [int(np.count_nonzero(x[j] > y)) for x, y in zip(test, t)]
        draws.append(dict(id=f'H{number}', draw=draw, t_left=t[0], t_right=t[1],
                          hits_left=a, hits_right=b, difference=(a-b)/TEST))
    lo, hi = np.quantile([d['difference'] for d in draws],
                         [0.00625, 0.99375], method='linear')
    if lo > MARGIN:
        verdict = 'supported'
    elif hi <= MARGIN:
        verdict = 'contradicted'
    else:
        verdict = 'inconclusive'
    row = dict(id=f'H{number}', n=n, scene=scene, left=left, right=right,
               left_only=left_only, right_only=right_only, trials=TEST,
               difference=point, lower=lo, upper=hi, margin=MARGIN,
               replicates=REPLICATES, decision=verdict)
    print(f"H{number}  {point:+.3%}  [{lo:+.3%}, {hi:+.3%}]  {verdict}")
    return row, draws


def main(source, dest):
    raw = audit(source)
    predictions = verify(source / 'summary.csv')
    table(dest / 'oracle.csv', predictions)
    results, draws = [], []
    for index, spec in enumerate(PLAN, 1):
        row, sample = compare(raw, index, *spec)
        results.append(row)
        draws.extend(sample)
    table(dest / 'contrasts.csv', results)
    table(dest / 'resamples.csv', draws)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data_dir', type=Path)
    p.add_argument('output_dir', type=Path)
    args = p.parse_args()
    args.output_dir.mkdir(exist_ok=True)
    main(args.data_dir, args.output_dir)
