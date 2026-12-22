"""Validate the planned grid and reconstruct matched model differences, stdlib only."""
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import argparse
import csv
import itertools

KEY = ('side', 'n', 'pad', 'phase', 'order', 'tile', 'ways')
SIZES = {p+d for p in (128, 256, 512, 1024) for d in (-16, -8, -4, -1, 0, 1, 4, 8, 16)}
PHASES = (0, 1, 8, 16, 112, 496)
PADS = (0, 1, 2, 4, 8, 16)
TILES = (0, 8, 16, 32, 64)
WAYS = (1, 2, 4, 8, 16)
TYPES = ('hit', 'cold', 'conflict', 'capacity')


def validate(ok, message):
    if not ok:
        raise ValueError(message)


def write_csv(path, fields, rows):
    with path.open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def key(r):
    return (r['side'], int(r['n']), int(r['pad']), int(r['phase']),
            r['order'], int(r['tile']), int(r['ways']))


@lru_cache(None)
def touched(r, c, padding, offset):
    """Union of inclusive line intervals touched by logical rows only."""
    last = -1
    total = 0
    for i in range(r):
        start = offset + (c + padding) * i
        end = (start + c - 1) // 16
        total += end - max(start // 16, last + 1) + 1
        last = end
    return total


def grid():
    expected = dict.fromkeys(itertools.product(
        'AB', SIZES, PADS, PHASES, ('row', 'col'), TILES, WAYS), 1)
    for side, order in [('B', 'row'), ('A', 'col')]:
        for n, p, ph, t in itertools.product(range(480, 545), range(17), PHASES, TILES):
            k = (side, n, p, ph, order, t, 8)
            expected[k] = expected.get(k, 0) + 2
    return expected


def results(source, dest):
    dest.mkdir(parents=True, exist_ok=True)
    expected = grid()
    validate(Counter(expected.values()) == {1:126360, 2:63060, 3:3240}, 'grid definition')
    baselines, shadows = {}, {}
    distribution = defaultdict(Counter)
    class_audit = Counter()
    seen_rows = 0
    n_pairs = 0
    headers = KEY + ('broad', 'dense', 'copies', 'conflict0', 'conflictp', 'total0', 'totalp',
                     'saved_read_conflict', 'saved_write_conflict', 'saved_cold', 'saved_capacity',
                     'saved_conflict', 'saved_total', 'conflict_per_1000', 'total_per_1000')
    with (source / 'model.csv').open(newline='') as fi, (dest / 'contrasts.csv').open('w', newline='') as fo:
        w = csv.writer(fo, lineterminator='\n')
        w.writerow(headers)
        for r in csv.DictReader(fi):
            k = key(r)
            side, n, p, ph, order, tile, ways = k
            broad, dense = int(r['broad']), int(r['dense'])
            mask = expected.pop(k, None)
            validate(mask is not None and (broad, dense) == (mask & 1, mask >> 1), ('grid', k))
            validate(int(r['sets'])*ways == 512, ('capacity', k))
            seen_rows += 1
            rows, cols, pa, pb = (n, 96, 0, p) if side == 'B' else (96, n, p, 0)
            copies = rows*cols
            load = tuple(int(r['read_'+name]) for name in TYPES)
            store = tuple(int(r['write_'+name]) for name in TYPES)
            validate(min(load+store) >= 0 and sum(load) == sum(store) == copies, ('totals', k))
            validate(load[1] == touched(rows, cols, pa, 0)
                     and store[1] == touched(cols, rows, pb, ph), ('line footprints', k))
            fa = []
            for op, counts in [('read', load), ('write', store)]:
                hm = int(r[op+'_hit_shadow_miss'])
                validate(0 <= hm <= counts[0], ('set hit / shadow miss', k))
                fa.append(counts[1] + counts[3] + hm)
                if broad:
                    class_audit['hm'] += hm
                    class_audit['accesses'] += copies
            validate(shadows.setdefault(k[:-1], fa) == fa, ('inconsistent FA shadow', k))
            now = (load[2], store[2], load[1]+store[1], load[3]+store[3])
            base = (side, n, ph, order, tile, ways)
            if p == 0:
                baselines[base] = now
                continue
            ref = baselines[base]
            delta = tuple(a-b for a, b in zip(ref, now))
            x, total = sum(delta[:2]), sum(delta)
            n_pairs += 1
            w.writerow(k+(broad, dense, copies, sum(ref[:2]), sum(now[:2]), sum(ref), sum(now)) +
                       delta + (x, total, f'{1000*x/copies:.8f}', f'{1000*total/copies:.8f}'))
            if broad:
                sign = lambda v: 'fewer' if v > 0 else 'more' if v < 0 else 'equal'
                for group in [('all', 'all', 'all', 'all', 'all'), (side, order, tile, p, ways),
                              (side, order, tile, 'all', 'all'), ('all', 'all', 'all', p, 'all'),
                              ('all', 'all', 'all', 'all', ways)]:
                    c = distribution[group]
                    c['pairs'] += 1
                    c['x_'+sign(x)] += 1
                    c['m_'+sign(total)] += 1
                    c['fewer_x_more_m'] += x > 0 and total < 0
                    c['fewer_x_same_m'] += x > 0 and total == 0
                class_audit['pairs'] += 1
    validate(not expected and seen_rows == 192660 and len(shadows) == 88980, 'model completeness')
    validate(class_audit['pairs'] == 108000 and n_pairs == 167700, ('pair count', n_pairs))
    metrics = ('pairs', 'x_fewer', 'x_equal', 'x_more', 'm_fewer', 'm_equal', 'm_more',
               'fewer_x_more_m', 'fewer_x_same_m')
    write_csv(dest/'broad-summary.csv', ('side','order','tile','pad','ways')+metrics,
              (g + tuple(counts[m] for m in metrics) for g, counts in distribution.items()))
    print(f'Model verified: {seen_rows:,} rows, {len(shadows):,} streams, {n_pairs:,} paired contrasts.')
    print(f"Factorial only: {class_audit['pairs']:,} paired contrasts, "
          f"{class_audit['hm']:,} set-hit/shadow-miss events in {class_audit['accesses']:,} references.")
    print('Broad summary:', dict(distribution[('all',)*5]))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw_dir', type=Path)
    parser.add_argument('results_dir', type=Path)
    a = parser.parse_args()
    results(a.raw_dir, a.results_dir)
