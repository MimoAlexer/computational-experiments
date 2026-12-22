#!/usr/bin/env python3
"""Cross-check the exploratory census, including independent BFS replays."""
import argparse
from collections import defaultdict
from itertools import zip_longest
from math import fsum,sqrt
from pathlib import Path
from statistics import fmean,stdev

from check_tables import records, check, close, graph, decode, GRIDS, METHODS, CONTRASTS


def distance_counts(w,h):
    # Every offset with two nonzero components has two orientations.
    counts = [0]*(w+h-1)
    for dx in range(w):
        for dy in range(h):
            if dx+dy:
                counts[dx+dy] += (1+bool(dx and dy))*(w-dx)*(h-dy)
    return counts[1:]


def bfs_buckets(w,h,mask):
    """Use breadth-first distances from each source, no preorder or LCA."""
    edges, _ = graph(w,h)
    adj = decode(w*h,edges,mask)
    buckets = [0]*(w+h-1)
    for start in range(w*h):
        dist = [-1]*(w*h)
        dist[start] = 0
        frontier = [start]
        sx,sy = start%w,start//w
        for u in frontier:
            if u>start:
                buckets[abs(sx-u%w)+abs(sy-u//w)] += dist[u]
            for v in adj[u]:
                if dist[v]<0:
                    dist[v] = 1+dist[u]
                    frontier.append(v)
        check(len(frontier)==w*h,'disconnected')
    return buckets[1:]


def check_ci(row, columns, values):
    center = fmean(values)
    half = 1.96*stdev(values)/sqrt(len(values))
    for name,val in zip(columns.split(),(center,center-half,center+half)):
        close(row[name],val,(name,row))


def run(d):
    rows = defaultdict(list)
    checks = set()
    exceptions = {}
    for r in records(d,'route_reversals'):
        k = (int(r['w']),int(r['h']),r['panel'],r['block'],r['comparator'])
        check(k not in exceptions,k)
        exceptions[k] = r
        for method in ('dfs_random',k[-1]):
            checks.add(k[:4]+(method,))
    # Also audit the first 32x32 plate and one tree at the largest size by BFS.
    for m in ('dfs_random','kruskal','wilson_random'):
        checks.add((32,32,'A','0',m))
    checks.add((64,64,'A','0','dfs_random'))
    bfs_count = 0
    pair_count = 0
    counts = {grid:distance_counts(*grid) for grid in GRIDS}
    for obs,tree,r in zip_longest(records(d,'mazes'),records(d,'trees'),records(d,'pair_census')):
        w,h = int(r['w']),int(r['h'])
        n = w*h
        k = (w,h,r['panel'],r['block'],r['method'])
        for t in (obs,tree):
            check((int(t['w']),int(t['h']),t['panel'],t['block'],t['method'])==k,k)
        sums = list(map(int,r['distance_sums_by_manhattan'].split('|')))
        pairs = n*(n-1)//2
        pair_count += pairs
        check(len(sums)==w+h-2 and sum(sums)==int(obs['sum_distances']),k)
        check(sum(counts[w,h])==pairs==int(r['pairs']),k)
        for md,(s,c) in enumerate(zip(sums,counts[w,h]),1):
            check(s>=md*c and (s-md*c)%2==0 and s<=int(float(obs['diameter']))*c,k)
        exact = fsum(s/md for md,s in enumerate(sums,1))/pairs
        wall = (sums[0]-(n-1))/((w-1)*(h-1))
        close(r['census_tortuosity'],exact,k)
        close(r['wall_detour'],wall,k)
        if k in checks:
            check(sums==bfs_buckets(w,h,int(tree['mask_hex'],16)),k)
            checks.remove(k)
            bfs_count += 1
        rows[w,h,r['method']].append((exact,wall,float(obs['tortuosity']),k[:4]))
    check(not checks,'missing requested BFS replays')
    check(pair_count==96939540480,'incorrect census size')
    expected = {(w,h,m) for w,h in GRIDS for m in METHODS}
    for r in records(d,'census_summary'):
        k = int(r['w']),int(r['h']),r['method']
        expected.remove(k)
        a,b,c,_ = zip(*rows[k])
        check(len(a)==2048==int(r['n']),k)
        err = [s-t for s,t in zip(c,a)]
        check_ci(r,'census_mean census_lo95 census_hi95',a)
        check_ci(r,'wall_mean wall_lo95 wall_hi95',b)
        check_ci(r,'sample_minus_census error_lo95 error_hi95',err)
        close(r['error_rms'],sqrt(fmean(x*x for x in err)),k)
    check(not expected,'incomplete census summary')
    expected = {(w,h,METHODS[a],METHODS[b]) for w,h in GRIDS for a,b in CONTRASTS}
    for r in records(d,'census_contrasts'):
        w,h,a,b = int(r['w']),int(r['h']),r['left'],r['right']
        expected.remove((w,h,a,b))
        delta, walls = [], []
        for u,v in zip(rows[w,h,a],rows[w,h,b]):
            check(u[3]==v[3],'unaligned block')
            delta.append(u[0]-v[0])
            walls.append(u[1]-v[1])
            if a=='dfs_random' and b in ('kruskal','wilson_random') and (u[2]<v[2] or u[0]<v[0]):
                x = exceptions.pop(u[3]+(b,))
                close(x['sampled_difference'],u[2]-v[2],x)
                close(x['census_difference'],u[0]-v[0],x)
        check(len(delta)==int(r['n'])==2048,r)
        check((sum(x<0 for x in delta),delta.count(0),sum(x>0 for x in delta))==
              tuple(int(r[k]) for k in ('below','ties','above')),r)
        check_ci(r,'census_difference lo95 hi95',delta)
        check_ci(r,'wall_difference wall_lo95 wall_hi95',walls)
    check(not expected and not exceptions,'missing census contrasts or extraneous exceptions')
    print(f'PASS  {pair_count:,} pairs reconciled by integer sums and parity, {bfs_count} independent full BFS replays, all census summaries and contrasts')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    run(p.parse_args().directory)
