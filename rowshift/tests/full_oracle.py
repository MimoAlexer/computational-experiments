"""Spot-check full-sized raw model rows via a separate Python ordered-map LRU."""
from collections import OrderedDict, Counter
from pathlib import Path
import argparse
import csv


def reference(r):
    n, p, ph, t, w = [int(r[k]) for k in ('n','pad','phase','tile','ways')]
    nr, nc, pa, pb = (n,96,0,p) if r['side']=='B' else (96,n,p,0)
    ns = 512//w
    ways = [OrderedDict() for _ in range(ns)]
    full = OrderedDict()
    seen = set()
    out = Counter()
    step = t or max(nr, nc)
    for bi in range(0, nr, step):
        for bj in range(0, nc, step):
            ir = range(bi, min(bi+step,nr))
            jr = range(bj, min(bj+step,nc))
            cells = ((i,j) for i in ir for j in jr) if r['order']=='row' else ((i,j) for j in jr for i in ir)
            for i,j in cells:
                for op, word in (('read_', i*(nc+pa)+j), ('write_',2**20+ph+j*(nr+pb)+i)):
                    tag = word//16
                    at = ways[tag % ns]
                    if tag in at:
                        out[op+'hit'] += 1
                        if tag not in full:
                            out[op+'hit_shadow_miss'] += 1
                    elif tag not in seen:
                        out[op+'cold'] += 1
                    elif tag in full:
                        out[op+'conflict'] += 1
                    else:
                        out[op+'capacity'] += 1
                    seen.add(tag)
                    for cache, limit in ((at,w),(full,512)):
                        cache[tag] = True
                        cache.move_to_end(tag)
                        if len(cache) > limit:
                            cache.popitem(last=False)
    for op in ('read_', 'write_'):
        for field in ('hit','cold','conflict','capacity','hit_shadow_miss'):
            name = op + field
            if out[name] != int(r[name]):
                raise ValueError((name, out[name], r))
    return nr*nc*2


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('model_csv', type=Path)
    args = p.parse_args()
    # A priori endpoints, different geometries and phases, and fractional pitches.
    targets = {(s,n,p,0,o,0,8) for s,o in [('A','col'),('B','row')]
               for n in (496,512) for p in (0,1,16)}
    for x,(w,t,ph) in enumerate(zip((1,2,4,8,16),(8,16,32,64,0),(1,8,16,112,496))):
        for s,o in [('A','row'),('B','col')]:
            targets.add((s, (127,260,513,1008,1040)[x], (1,8,2,4,16)[x],ph,o,t,w))
    targets.update([('B',503,9,8,'row',32,8),('A',541,11,1,'col',64,8)])
    count = len(targets)
    refs = 0
    with args.model_csv.open(newline='') as f:
        for r in csv.DictReader(f):
            key = (r['side'],int(r['n']),int(r['pad']),int(r['phase']),r['order'],int(r['tile']),int(r['ways']))
            if key in targets:
                targets.remove(key)
                refs += reference(r)
    if targets:
        raise ValueError(targets)
    print(f'Ordered-map oracle matched {count} full-size cases, {refs:,} individual references.')


if __name__ == '__main__':
    main()
