"""Verify archive members, then optionally compare reconstructed tables."""
from hashlib import sha256
import csv
import math
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def digest(path):
    h=sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20), b''):
            h.update(b)
    return h.hexdigest()


def verify():
    paths=set()
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        value,path=line.split('  ',1)
        if path in paths or not (ROOT/path).resolve().is_relative_to(ROOT):
            raise ValueError(f'Unsafe or duplicated path {path}')
        paths.add(path)
        if digest(ROOT/path)!=value:
            raise ValueError(f'Integrity mismatch: {path}')
    print(f'Checksums verified for {len(paths)} archived files.')


def compare(expected,actual):
    if digest(expected)==digest(actual):
        print(f'{expected.name}: byte-identical')
        return
    # Computed floating-point cells can differ at the last digit across libm builds.
    # Identifiers, gate decisions, flags, counters and missing values must match.
    floats = {'ratio','log_ratio','plain_ns_per_copy','candidate_ns_per_copy',
              'median_ratio','lo','hi','scaled_log_mad','fraction_ge_1ms',
              'abba_ratio','baab_ratio','early_ratio','late_ratio','log_median_gap',
              's1_median_ratio','s1_lo','s1_hi','s2_median_ratio','s2_lo','s2_hi'}
    with expected.open(newline='') as a,actual.open(newline='') as b:
        x,y=csv.DictReader(a),csv.DictReader(b)
        if x.fieldnames!=y.fieldnames:
            raise ValueError('Column mismatch')
        for i,(r,s) in enumerate(zip(x,y,strict=True),2):
            for c in x.fieldnames:
                if r[c]==s[c]:
                    continue
                if c not in floats or not math.isclose(float(r[c]),float(s[c]),rel_tol=1e-9,abs_tol=1e-11):
                    raise ValueError((expected.name,i,c,r[c],s[c]))
    print(f'{expected.name}: equivalent with floating-point tolerance')


if __name__=='__main__':
    if len(sys.argv)==1:
        verify()
    else:
        for name in ('contrasts.csv','broad-summary.csv','quartets.csv','session-audit.csv','native-gate.csv','phase-sensitivity.csv','heatmap.csv'):
            compare(ROOT/'results'/name,Path(sys.argv[1])/name)
