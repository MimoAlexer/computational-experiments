#!/usr/bin/env python3
"""Exploratory consequences, after measurement. No new grid searches.

All comparisons use the frozen panel and witnesses. Intervals use integer
arithmetic. The supplied S8 visibility witness is rounded on a common decimal
lattice, proving attainability on a grid that does not nest with q=16.
"""
from pathlib import Path
import argparse
from fractions import Fraction
from math import isqrt
import sys
from statistics import fmean
from calibration import rows,write,check,Q
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tests'))
import oracle as independent

SCALE=independent.SCALE  # 10^24 subdivisions of one tick
T=independent.T

def decode(a):
    return [tuple(map(int,s.split(':'))) for s in a['path'].split()]

def encode(path):
    return ' '.join(f'{x}:{y}' for x,y in path)

def interval_sqrt(n):
    z=n*SCALE**2
    low=isqrt(z)
    return low,low+(low*low!=z)

def norm_pair(a,b,k):
    x,y=sorted([abs(a[0]-b[0]),abs(a[1]-b[1])],reverse=True)
    if not k:
        return interval_sqrt(x*x+y*y)
    check(k==8,'expected the octile norm')
    return tuple((x-y)*SCALE+y*p for p in interval_sqrt(2))

def path_bounds(path,k=0):
    return tuple(map(sum,zip(*(norm_pair(a,b,k) for a,b in zip(path,path[1:])))))

def ratio_bounds(a,b,e):
    # 100 * (a - b) / e with positive e. Evaluating both denominator
    # endpoints matters when the difference changes sign across cases.
    check(e[0]>0,'zero reference')
    v=[Fraction(100*(x-y),z) for x in a for y in b for z in e]
    return min(v),max(v)

def average(bounds):
    return tuple(sum(col,Fraction(0))/len(bounds) for col in zip(*bounds))

def rounded(pair):
    out=[]
    for i,x in enumerate(pair):
        a=x*10**10
        y=-(int((-a)//1)) if i else int(a//1)
        sign='-' if y<0 else ''
        out.append(f'{sign}{abs(y)//10**10}.{abs(y)%10**10:010d}')
    return out

def param_hits(a,z,box):
    """Independent of the oracle's projection test. Use rational clipping."""
    left,right=Fraction(0),Fraction(1)
    for i in [0,1]:
        diff=z[i]-a[i]
        if not diff:
            if not (box[i]<a[i]<box[i+2]):
                return False
        else:
            u,v=sorted([Fraction(box[j]-a[i],diff) for j in (i,i+2)])
            left=max(left,u)
            right=min(right,v)
    return left<right

def decimal_path(scene,ref):
    """Round the minor coordinate down at each major-axis integer slice."""
    step=T//10
    check(all(z%step==0 for p in scene.vertices() for z in p),'off-grid corner')
    out=[ref[0]]
    expected_axis=expected_diag=axis=diag=0
    for a,b in zip(ref,ref[1:]):
        x,y=[u//step for u in a]
        dx,dy=[(v-u)//step for u,v in zip(a,b)]
        count=max(abs(dx),abs(dy))
        expected_diag+=min(abs(dx),abs(dy))
        expected_axis+=count-min(abs(dx),abs(dy))
        for j in range(1,count+1):
            pt=((x+dx*j//count)*step,(y+dy*j//count)*step)
            last=out[-1]
            tx,ty=abs(pt[0]-last[0]),abs(pt[1]-last[1])
            check(max(tx,ty)==step and min(tx,ty) in (0,step),'illegal step')
            check(0<=pt[0]<=24*T and 0<=pt[1]<=18*T,'outside study box')
            check(independent.visible(last,pt,scene.rects),'SAT intersection')
            check(not any(param_hits(last,pt,r) for r in scene.rects),'parameter intersection')
            if tx and ty:
                diag+=1
            else:
                axis+=1
            out.append(pt)
        check(out[-1]==b,'wrong corner')
    check(out[0]==scene.start and out[-1]==scene.goal,'wrong endpoints')
    check((axis,diag)==(expected_axis,expected_diag),'octile norm not preserved')
    return out,axis,diag

def main(raw,out):
    grid={(a['id'],int(a['q']),int(a['k'])):a for a in rows(raw/'held/grid.csv')}
    vg={(a['id'],int(a['k'])):a for a in rows(raw/'held/reference.csv')}
    bounds=[]
    certs=[]
    audit=[]
    for scene in independent.scenes('held'):
        n=scene.name
        ref8=decode(vg[n,8])
        pts,axes,diags=decimal_path(scene,ref8)
        # Lower bound by flooring each graph weight before Floyd-Warshall.
        # Upper bound by the cost of any verified feasible witness.
        def envelope(k):
            lb=independent.reference_labels(scene,k)[scene.goal]
            ub=path_bounds(decode(vg[n,k]),k)[1]
            check(0<lb<=ub and ub-lb<10**6,'reference interval')
            return lb,ub
        e,s8=envelope(0),envelope(8)
        c16=path_bounds(decode(grid[n,1,16]))
        proof=ratio_bounds(s8,c16,e)
        bounds.append(proof)
        fine=path_bounds(decode(grid[n,16,8]))
        p10=path_bounds(pts)
        check(p10[0]<=s8[1] and p10[1]>=s8[0],'q10 witness mismatch')
        first=next((q for q in Q if path_bounds(decode(grid[n,q,8]))[1]<c16[0]),None)
        if proof[0]>0:
            status='S16 below S8 lower bound'
            check(first is None,'lower bound contradiction')
        elif first is not None:
            status='S8 shorter at a tested q'
        else:
            check(proof==(0,0) and e==c16==p10,'unresolved')
            status='aligned tie'
        group='integer' if all(z%T==0 for p in scene.vertices() for z in p) else 'decimal'
        lo,hi=rounded(proof)
        audit.append(dict(id=n,group=group,margin_low_pp=lo,margin_high_pp=hi,
                          first_strict_S8_q=first or '',status=status,E_low=e[0],E_high=e[1],
                          S8_low=s8[0],S8_high=s8[1],coarse_S16_low=c16[0],coarse_S16_high=c16[1]))
        certs.append(dict(id=n,q=10,k=8,axis_steps=axes,diagonal_steps=diags,
                          cost=(axes+diags*(2**.5))/10,path=encode(pts)))
    write(out/'constructed_q10.csv',certs)
    write(out/'bounds.csv',audit)
    strat=[]
    for group in ('all','integer','decimal'):
        ix=[i for i,a in enumerate(audit) if a['group']==group or group=='all']
        names=[audit[i]['id'] for i in ix]
        def mean(q,k):
            def excess(n):
                e=float(vg[n,0]['cost'])
                length=float(vg[n,k]['cost'] if q==10 else grid[n,q,k]['cost'])
                return 100*(length-e)/e
            return fmean(excess(n) for n in names)
        lo,hi=rounded(average([bounds[i] for i in ix]))
        strat.append(dict(group=group,n=len(names),k8_q1_pct=mean(1,8),k8_q16_pct=mean(16,8),
                          k8_q10_floor_pct=mean(10,8),k16_q1_pct=mean(1,16),
                          margin_low_pp=lo,margin_high_pp=hi))
    write(out/'groups.csv',strat)
    print('Supplement only, after primary results. No additional grid searches.')
    print('S8 witnesses',len(certs),'steps',sum(a['axis_steps']+a['diagonal_steps'] for a in certs))
    for status in sorted(set(r['status'] for r in audit)):
        print(status,[r['id'] for r in audit if r['status']==status])
    for a in strat:
        print(a)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('raw',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    main(args.raw,args.out)
