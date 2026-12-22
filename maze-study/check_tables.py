#!/usr/bin/env python3
"""Independent raw-output audit (Python >=3.10, standard library only).

Decode saved masks with a different tree root, evaluate diameters by merging
subtrees, and use rerooted distances rather than the Rust edge-cut sum.
Rebuild the predeclared means, percentiles, contrasts and interval decisions.
"""
import argparse
import csv
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import fmean, stdev

GRIDS = [(16, 16), (32, 32), (64, 64), (64, 16)]
METHODS = ['dfs_random', 'dfs_nw', 'kruskal', 'wilson_random', 'wilson_nw']
TAGS = dict(zip(METHODS, [3, 3, 4, 5, 5]))
METRICS = ('leaf_fraction mean_path diameter tortuosity perimeter_leaf interior_leaf '
           'sample_length turn_fraction nw_se ne_sw perimeter_minus_interior nw_se_minus_ne_sw').split()
CONTRASTS = [(0, 2), (0, 3), (2, 3), (0, 1), (3, 4), (1, 2), (1, 4)]
MASK = (1 << 64) - 1


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def close(actual, expected, key):
    if not math.isclose(float(actual), float(expected), rel_tol=3e-12, abs_tol=2e-11):
        raise AssertionError(f'{key}: {actual} != {expected}')


def records(d, stem):
    with (d / (stem + '.csv')).open(encoding='ascii', newline='') as f:
        yield from csv.DictReader(f)


def finalizer(x):
    for shift, multiplier in ((30, 0xbf58476d1ce4e5b9), (27, 0x94d049bb133111eb)):
        x = ((x ^ (x >> shift)) * multiplier) & MASK
    return x ^ (x >> 31)


def key(gi, pi, block, tag):
    address = bytes((2, gi, pi)) + block.to_bytes(4, 'big') + bytes((tag,))
    return finalizer(0x4d415a455f323631 ^ int.from_bytes(address, 'big'))


def stream(seed):
    def rotate(x, k):
        x &= MASK
        return ((x << k) | (x >> (64 - k))) & MASK
    a, b, c, d = [finalizer((seed + i * 0x9e3779b97f4a7c15) & MASK) for i in range(1, 5)]
    while True:
        yield (rotate(a + d, 23) + a) & MASK
        a, b, c, d = a ^ d ^ b, b ^ c ^ a, c ^ a ^ ((b << 17) & MASK), rotate(d ^ b, 45)


def below(rng, bound):
    x = next(rng)
    while x < (1 << 64) % bound:
        x = next(rng)
    return x % bound


def graph(w, h):
    edges = []
    for u in range(w * h):
        if u % w < w - 1:
            edges.append((u, u + 1))
        if u // w < h - 1:
            edges.append((u, u + w))
    perimeter = {v for v in range(w*h) if v % w in (0, w-1) or v // w in (0, h-1)}
    return edges, perimeter


def decode(n, edges, mask):
    check(mask.bit_length() <= len(edges) and mask.bit_count() == n - 1, 'invalid mask')
    neighbors = [[] for _ in range(n)]
    for flag, (u, v) in zip(bin(mask)[2:][::-1], edges):
        if flag == '1':
            neighbors[u].append(v)
            neighbors[v].append(u)
    return neighbors


def measure_independently(w, h, edges, perimeter, mask, endpoints):
    n = w * h
    adj = decode(n, edges, mask)
    leaves = [u for u in range(n) if len(adj[u]) == 1]
    outer = sum(u in perimeter for u in leaves)
    inner = len(leaves) - outer
    # Start near the center. A connected graph with n-1 edges is a tree.
    root = w * (h // 2) + w // 2
    parent, depth = [-1]*n, [0]*n
    visit = [root]
    parent[root] = root
    for u in visit:
        for v in adj[u]:
            if parent[v] < 0:
                parent[v] = u
                depth[v] = depth[u]+1
                visit.append(v)
    check(len(visit) == n, 'not connected')
    # A diameter comprises two longest disjoint descending branches at some
    # common ancestor. Compute each candidate on the fly as a child is added.
    size, height = [1]*n, [0]*n
    diameter = 0
    for u in visit[:0:-1]:
        p = parent[u]
        diameter = max(diameter, height[u] + 1 + height[p])
        height[p] = max(height[p], height[u] + 1)
        size[p] += size[u]
    sums = [0]*n
    sums[root] = sum(depth)
    for u in visit[1:]:
        sums[u] = sums[parent[u]] + n - 2*size[u]
    check(sum(sums) % 2 == 0, 'odd ordered-pair distance sum')
    distance_sum = sum(sums)//2

    def route(a, b):
        left, right = [a], [b]
        while depth[a] > depth[b]:
            a = parent[a]
            left.append(a)
        while depth[b] > depth[a]:
            b = parent[b]
            right.append(b)
        while a != b:
            a, b = parent[a], parent[b]
            left.append(a)
            right.append(b)
        path = left + right[-2::-1]
        turns = sum(abs(x-y) != abs(y-z) for x, y, z in zip(path, path[1:], path[2:]))
        return len(path)-1, turns
    return (outer, inner, distance_sum, diameter, route(0, n-1)[0],
            route(w-1, n-w)[0], [route(a, b) for a, b in endpoints])


def audit_small(d):
    exact = defaultdict(dict)
    for row in records(d, 'exact'):
        k = row['w'], row['h'], row['method']
        mask = int(row['mask'])
        p = Fraction(int(row['num']), int(row['den']))
        shape = tuple(Fraction(row[m]) for m in ('leaf_fraction','mean_path','diameter','all_pairs_tortuosity'))
        exact[k][mask] = p, shape
    count = sum(map(len, exact.values()))
    check(count == 1055 and len(exact) == 15, 'tiny law size')
    seen = set()
    for row in records(d, 'laws'):
        k = row['w'], row['h'], row['method']
        check(k in exact and k not in seen, k)
        seen.add(k)
        items = list(exact[k].values())
        mass = [p for p, shape in items if p]
        check(len(items) == int(row['trees']) and len(mass) == int(row['support']), k)
        check(min(mass)==Fraction(row['min_positive']) and max(mass)==Fraction(row['max_mass']), k)
        tv = sum(abs(p - Fraction(1,len(items))) for p, shape in items)/2
        check(tv == Fraction(int(row['tv_num']),int(row['tv_den'])), k)
        close(row['tv_uniform'], tv, k)
        for j, metric in enumerate(('mean_leaf_fraction','mean_path','mean_diameter','mean_tortuosity')):
            check(sum(p*shape[j] for p,shape in items) == Fraction(row[metric]), (k,metric))
    check(len(seen)==15,'incomplete exact summary')
    freq = defaultdict(dict)
    log = math.log(2*count/0.01)
    for row in records(d, 'frequencies'):
        k = row['w'], row['h'], row['method']
        m, n = int(row['mask']), int(row['draws'])
        hits = int(row['count'])
        q = exact[k][m][0]
        check(m not in freq[k] and n == 250000 and 0 <= hits <= n, k)
        check(q == Fraction(int(row['num']),int(row['den'])), k)
        p = float(q)
        bound = math.sqrt(2*p*(1-p)*log/n) + 2*log/(3*n)
        err = abs(hits/n-p)
        for name, expected in zip(('empirical','abs_error','bound'),(hits/n,err,bound)):
            close(row[name], expected, k)
        check(row['flag']=='0' and err<=bound and (p>0 or hits==0), ('unexpected audit flag',k,m))
        freq[k][m] = hits, err, err/bound
    check(freq.keys() == exact.keys(), 'missing frequency group')
    seen = set()
    for row in records(d, 'sampler_audit'):
        k = row['w'], row['h'], row['method']
        check(k not in seen and freq[k].keys()==exact[k].keys(), k)
        seen.add(k)
        hits, err, ratio = zip(*freq[k].values())
        check(sum(hits)==int(row['draws'])==250000, k)
        check(int(row['flags'])==int(row['impossible_draws'])==0,k)
        check(sum(bool(x) for x in hits)==int(row['observed_support']),k)
        check(sum(bool(x[0]) for x in exact[k].values())==int(row['exact_support']),k)
        for label, expected in zip(('tv_to_exact','max_abs_error','max_error_over_bound'),
                                   (math.fsum(err)/2, max(err), max(ratio))):
            close(row[label],expected,k)
    check(len(seen)==15,'incomplete frequency summary')
    print('PASS  15 sampler diagnostics, 1,055 exact and empirical rows, no flags',flush=True)


def raw_check(d, full):
    raw = records(d, 'mazes')
    trees = records(d, 'trees')
    paths = records(d, 'routes')
    data = defaultdict(list)
    first = None
    total = checked = 0
    for gi, (w,h) in enumerate(GRIDS):
        n = w*h
        edges, perimeter = graph(w, h)
        for pi, panel in enumerate('AB'):
            for i in range(1024):
                base = (str(w),str(h),panel,str(i))
                keys = [key(gi, pi, i, tag) for tag in range(6)]
                root = below(stream(keys[1]), n)
                pair_rng = stream(keys[2])
                endpoints, direct, rows = [], [], []
                for j in range(32):
                    r = next(paths)
                    check(tuple(r[k] for k in ('w','h','panel','block','pair'))==base+(str(j),),base)
                    a, b = below(pair_rng, n), below(pair_rng, n-1)
                    b += b >= a
                    md = abs(a%w-b%w) + abs(a//w-b//w)
                    check((int(r['a']),int(r['b']),int(r['manhattan']))==(a,b,md) and a!=b,base)
                    endpoints.append((a,b))
                    direct.append(md)
                    rows.append(r)
                record = {}
                for m in METHODS:
                    obs = next(raw)
                    tree = next(trees)
                    ctx = base + (m,)
                    for r in (obs, tree):
                        check(tuple(r[k] for k in ('w','h','panel','block','method'))==ctx,ctx)
                    for column, tag in [('root_seed',1),('pair_seed',2),('maze_seed',TAGS[m])]:
                        check(int(obs[column],16)==keys[tag],(ctx,column))
                    start = str(root) if m.endswith('_random') else ('' if m=='kruskal' else '0')
                    check(obs['random_root']==str(root) and obs['generation_root']==start, ctx)
                    values = [(int(r[m+'_length']),int(r[m+'_turns'])) for r in rows]
                    for (length,bends),md in zip(values,direct):
                        check(length>=md and (length-md)%2==0 and 0<=bends<length,ctx)
                    outer, inner = int(obs['perimeter_leaves']), int(obs['interior_leaves'])
                    dist = int(obs['sum_distances'])
                    diameter = int(float(obs['diameter']))
                    diag = [int(float(obs[x])) for x in ('nw_se','ne_sw')]
                    mask = int(tree['mask_hex'],16)
                    check(mask.bit_count()==n-1 and mask.bit_length()<=len(edges),ctx)
                    if full or i in (0,1,7,511,1023):
                        actual = measure_independently(w,h,edges,perimeter,mask,endpoints)
                        check(actual==(outer,inner,dist,diameter,*diag,values), ('tree replay failed',ctx))
                        checked += 1
                    lengths, turns = zip(*values)
                    slots = sum(lengths)-32
                    check(int(obs['leaves'])==outer+inner and int(obs['turns'])==sum(turns)
                          and int(obs['turn_slots'])==slots,ctx)
                    per, core = outer/len(perimeter),inner/(n-len(perimeter))
                    expected = ((outer+inner)/n, 2*dist/(n*(n-1)), diameter,
                                fmean(v/md for v,md in zip(lengths,direct)),
                                per,core,fmean(lengths),sum(turns)/max(1,slots),
                                *diag,per-core,diag[0]-diag[1])
                    for metric, value in zip(METRICS, expected):
                        close(obs[metric],value,(ctx,metric))
                    record[m] = dict(zip(METRICS,expected))
                    total += 1
                if first is None and record['dfs_random']['nw_se'] < record['wilson_random']['nw_se']:
                    first = base + tuple(str(record[m]['nw_se']) for m in ('dfs_random','wilson_random'))
                data[base[:3]].append(record)
                data[base[:2]+('AB',)].append(record)
            print(f'PASS  {w}x{h} panel {panel}, {total:,} raw maze records so far',flush=True)
    check(all(next(x,None) is None for x in (raw,trees,paths)), 'unexpected extra rows')
    reversals = list(records(d, 'first_reversal'))
    check([tuple(r.values()) for r in reversals]==([] if first is None else [first]),'first reversal')
    print(f'PASS  {checked:,} masks independently replayed, {total*32:,} recorded routes checked', flush=True)
    return data


def verify_summary(d, data):
    def identity(row):
        return tuple(row[k] for k in ('w','h','panel'))
    def moments(row, x):
        n = len(x)
        check(n==int(row['n']),row)
        mean, sd = fmean(x), stdev(x)
        se = sd/math.sqrt(n)
        for name, val in zip(('mean','sd','se','lo95','hi95'),(mean,sd,se,mean-1.96*se,mean+1.96*se)):
            close(row[name],val,(name,row))
    expected = {(k,m,x) for k in data for m in METHODS for x in METRICS}
    for row in records(d,'summary'):
        k, m, metric = identity(row), row['method'], row['metric']
        expected.remove((k,m,metric))
        x = sorted(block[m][metric] for block in data[k])
        moments(row,x)
        for p in (5,50,95):
            close(row['p%02d'%p], x[math.ceil(len(x)*p/100)-1], (p,row))
    check(not expected,'missing summary')
    expected = {(k,METHODS[a],METHODS[b],x) for k in data for a,b in CONTRASTS for x in METRICS}
    for row in records(d,'contrasts'):
        k, a, b, metric = identity(row),row['left'],row['right'],row['metric']
        expected.remove((k,a,b,metric))
        x = [block[a][metric]-block[b][metric] for block in data[k]]
        moments(row,x)
        check((sum(y<0 for y in x),x.count(0),sum(y>0 for y in x))==
              tuple(int(row[k]) for k in ('below','ties','above')), row)
    check(not expected,'missing contrast')
    expected = {(k,x,*( (m,'dfs_random') if x=='leaf_fraction' else ('dfs_random',m) ))
                for k in data if k[2]!='AB' for m in ('kruskal','wilson_random') for x in METRICS[:4]}
    decisions = defaultdict(int)
    for row in records(d,'primary'):
        k, metric, a, b = identity(row),row['metric'],row['positive'],row['negative']
        expected.remove((k,metric,a,b))
        x = [block[a][metric]-block[b][metric] for block in data[k]]
        effect, se = fmean(x), stdev(x)/math.sqrt(len(x))
        lo, hi = effect-3.5*se, effect+3.5*se
        for col,val in zip(('effect','se','lo','hi'),(effect,se,lo,hi)):
            close(row[col],val,(row,col))
        decision = 'supports' if lo>0 else ('counterexample' if hi<0 else 'inconclusive')
        check(decision==row['decision'] and int(row['n'])==len(x)==1024, row)
        check(sum(y<0 for y in x)==int(row['reversals']) and x.count(0)==int(row['ties']), row)
        decisions[decision] += 1
    check(not expected, 'missing primary rows')
    print('PASS  720 summaries, 1,008 paired contrasts, 64 primary comparisons',dict(decisions))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--quick', action='store_true', help='Replay 200 representative trees instead of all. All numeric rows are still checked.')
    args = parser.parse_args()
    audit_small(args.directory)
    data = raw_check(args.directory, not args.quick)
    verify_summary(args.directory, data)


if __name__ == '__main__':
    main()
