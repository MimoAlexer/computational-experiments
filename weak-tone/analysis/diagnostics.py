"""Post hoc diagnostics on the locked trials. No new trials, fits, seeds or tests."""
from pathlib import Path
import argparse

import numpy as np
from scipy.fft import rfft
from scipy.stats import binomtest

from analyze import table
from audit import check_raw, key, records, replay, require, SEEDS, TEST, weights


def decompose(out):
    # Distinguish population thresholds, the fitted thresholds and the finite test set.
    model = {key(r): r for r in records(out/'oracle.csv')}
    decomposition = []
    for r in records(out/'contrasts.csv'):
        n = int(r['n'])
        left, right = (model[n, 'hz', r[name]] for name in ('left', 'right'))
        metric = 'p_weak' if r['scene'] == 'isolated' else 'p_hit_matched'
        ideal = float(left[metric+'_ideal']) - float(right[metric+'_ideal'])
        fit = float(left[metric]) - float(right[metric])
        obs = float(r['difference'])
        decomposition.append(dict(id=r['id'], nominal_model=ideal, fitted_model=fit,
                                  observed=obs, calibration_shift=fit-ideal,
                                  test_shift=obs-fit, interval_covers_nominal=int(
                                      float(r['lower']) <= ideal <= float(r['upper']))))
    table(out/'decomposition.csv', decomposition)
    for x in decomposition:
        print(x['id'], 'ideal / fitted / observed differences in percentage points',
              *[f"{100*x[k]:.3f}" for k in ('nominal_model', 'fitted_model', 'observed')])


def phase_diagnostic(source, out):
    n = 512
    windows = ('rectangular', 'blackman')
    raw = check_raw(source)
    summaries = {key(r): r for r in records(source/'summary.csv')}
    # The positive-frequency target response is exp(i * weak_phase). Recover the
    # two original phases, then compute strong leakage directly at the target.
    angles = np.array([replay(SEEDS['test'], i)[1:] for i in range(TEST)])
    phi, psi = angles.T
    theta = 2*np.pi*(1024-32/3)*np.arange(n)/4096
    leakage, hit = {}, {}
    for w in windows:
        cell = (n, 'hz', w)
        weight = weights(n, w)
        a, b = 2*rfft(np.stack([np.cos(theta), np.sin(theta)])*weight)[:, n//4]/weight.sum()
        leak = a*np.cos(phi) - b*np.sin(phi)
        leakage[w] = leak
        scores = raw['test', cell]
        # The four stored squared scores isolate the strong-weak cross term
        # regardless of the shared noise. This checks the reconstructed phases.
        lhs = scores[3]**2 - scores[2]**2 - scores[1]**2 + scores[0]**2
        rhs = 2*0.02*np.real(np.exp(-1j*psi)*leak)
        require(np.max(np.abs(lhs-rhs)) < 1e-12, f'phase reconstruction {w}')
        hit[w] = scores[3] > float(summaries[cell]['t_strong'])

    rect, black = windows
    offset = np.abs(np.degrees(np.angle(leakage[black]/leakage[rect])))
    rel = np.degrees(np.angle(np.exp(1j*psi)/leakage[rect]))
    index = np.floor(((rel+180.) % 360.)/30.).astype(int)
    rows = []
    for k in range(12):
        mask = index == k
        m = int(mask.sum())
        for w in windows:
            h = int(hit[w][mask].sum())
            lo, hi = binomtest(h, m).proportion_ci(method='wilson')
            rows.append(dict(center_deg=-165+30*k, window=w, hits=h, trials=m,
                             rate=h/m, low95=lo, high95=hi))
    overlap = dict(trials=TEST, both=int((hit[rect] & hit[black]).sum()),
                   rect_only=int((hit[rect] & ~hit[black]).sum()),
                   blackman_only=int((hit[black] & ~hit[rect]).sum()),
                   neither=int((~hit[rect] & ~hit[black]).sum()),
                   minimum_separation_deg=offset.min(), maximum_separation_deg=offset.max())
    require(sum(overlap[k] for k in ('both','rect_only','blackman_only','neither')) == TEST,
            'paired count sum')
    table(out/'phase.csv', rows)
    table(out/'overlap.csv', [overlap])
    print('Exploratory paired overlap at N = 512', overlap)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data_dir', type=Path)
    p.add_argument('evidence_dir', type=Path)
    args = p.parse_args()
    decompose(args.evidence_dir)
    phase_diagnostic(args.data_dir, args.evidence_dir)
