#!/usr/bin/env python3
"""Closed forms for the control panel. Run from the study root."""
import argparse
import csv
from fractions import Fraction
from math import atan, atan2, ceil, cos, degrees, hypot, pi, radians, sin, sqrt
from pathlib import Path

K = (4,8,16,32)
Q = (1,2,4,8,16)
EPS = 1e-9

def check(ok, text):
    if not ok:
        raise ValueError(text)

def rows(path):
    with open(path,newline='') as f:
        return list(csv.DictReader(f))

def write(path,data):
    data = list(data)
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f,fieldnames=data[0],lineterminator='\n')
        w.writeheader()
        w.writerows(data)

def unit_rays(k):
    first = [(1,0)]
    if k >= 8:
        first += [(1,1)]
    if k >= 16:
        first += [(2,1),(1,2)]
    if k == 32:
        first += [(3,1),(3,2),(2,3),(1,3)]
    first += [(0,1)]
    return sorted(first,key=lambda p: atan2(p[1],p[0]))

def angles(k):
    return [atan2(y,x) for x,y in unit_rays(k)]

def ratio(k,t):
    a = angles(k)
    for low,high in zip(a,a[1:]):
        if t <= high + 1e-14:
            weights = (sin(high-t) + sin(t-low)) / sin(high-low)
            check(abs(weights-cos(t-(low+high)/2)/cos((high-low)/2))<1e-12,
                  'sector identity')
            return weights
    raise ValueError(t)

def positive(x):
    return x if abs(x)>1e-11 else 0.0

def main(raw,out):
    out.mkdir(parents=True,exist_ok=True)
    c = {a['id']:a for a in rows('protocol/cases.csv') if a['split']!='held'}
    g = {(a['id'],int(a['q']),int(a['k'])):a for a in rows(raw/'grid.csv')}
    ref = {(a['id'],int(a['k'])):float(a['cost']) for a in rows(raw/'reference.csv')}
    check(len(g)==280 and len(ref)==70, 'calibration key count')
    angular=[]
    for i in range(1801):
        angle = i/20
        angular.append(dict(degrees=angle,**{f'S{k}_pct':positive(100*(ratio(k,radians(angle))-1)) for k in K}))
    write(out/'angular.csv',angular)
    extrema=[]
    for k,gap,wit in zip(K,(pi/2,pi/4,atan(1/2),atan(1/3)),('C02','C06','C07','C08')):
        moves = unit_rays(k)
        check(all(x*v-y*u==1 for (x,y),(u,v) in zip(moves,moves[1:])), 'nonunimodular')
        rays=angles(k)
        check(abs(max(b-a for a,b in zip(rays,rays[1:]))-gap)<1e-13,'largest sector')
        check(all(abs(ratio(k,a)-1)<1e-12 for a in rays),'nonzero aligned error')
        maximum=100*(1/cos(gap/2)-1)
        check(abs(100*(ratio(k,gap/2)-1)-maximum)<1e-12,'analytic peak')
        check(max(r[f'S{k}_pct'] for r in angular)<=maximum+1e-11,'sample above peak')
        dx,dy=int(c[wit]['gx'])-int(c[wit]['sx']),int(c[wit]['gy'])-int(c[wit]['sy'])
        w_pct=100*(float(g[wit,1,k]['cost'])/hypot(dx,dy)-1)
        extrema.append(dict(k=k,gap_deg=degrees(gap),bisector_deg=degrees(gap/2),
                            exact_angle_peak_pct=maximum,case=wit,dx=dx,dy=dy,
                            observed_angle_deg=degrees(atan2(dy,dx)),observed_pct=w_pct,
                            gap_to_peak_pp=positive(maximum-w_pct)))
    write(out/'extrema.csv',extrema)
    controls=[]
    phase=[]
    for name,a in c.items():
        if a['split']=='control':
            x,y=abs(int(a['gx'])-int(a['sx'])),abs(int(a['gy'])-int(a['sy']))
            e=hypot(x,y)
            check(abs(e-ref[name,0])<=EPS,'free Euclidean')
            for k in K:
                expected=e*ratio(k,atan2(y,x))
                if k==4:
                    check(abs(expected-(x+y))<=EPS,'Manhattan identity')
                if k==8:
                    check(abs(expected-(max(x,y)+(sqrt(2)-1)*min(x,y)))<=EPS,'octile identity')
                values=[float(g[name,q,k]['cost']) for q in Q]
                check(all(abs(v-expected)<=EPS for v in values+[ref[name,k]]),'free controls failed')
                controls.append(dict(id=name,k=k,dx=x,dy=y,euclidean=e,expected=expected,
                    observed=values[0],error_pct=positive(100*(values[0]-e)/e),
                    range_across_q=max(values)-min(values),max_abs_error=max(abs(v-expected) for v in values),
                    q1_settled=g[name,1,k]['settled'],q16_settled=g[name,16,k]['settled']))
        else:
            # Supplemental identity. The required rise is rounded up because
            # every S4/S8 path has a grid vertex at x=12 in the interior strip.
            y=Fraction(a['rectangles'].split()[-1])-9
            exact=6+2*hypot(8,y)
            check(abs(exact-ref[name,0])<=EPS,'phase Euclidean')
            for k,factor in [(4,1),(8,sqrt(2)-1)]:
                s=22+2*factor*float(y)
                check(abs(s-ref[name,k])<=EPS,'phase norm')
                for q in Q:
                    rise=ceil(q*y)/q
                    expected=22+2*factor*rise
                    observed=float(g[name,q,k]['cost'])
                    check(abs(observed-expected)<=EPS,'discrete rise identity')
                    phase.append(dict(id=name,k=k,q=q,rise=float(y),grid_rise=rise,
                        E=exact,S=s,predicted_L=expected,L=observed,abs_error=abs(observed-expected),
                        total_pct=100*(observed-exact)/exact,angular_pp=100*(s-exact)/exact,
                        grid_pp=positive(100*(observed-s)/exact)))
    write(out/'controls.csv',controls)
    write(out/'phase.csv',phase)
    ds=[float(g[n,q,8]['cost'])-float(g[n,q*2,8]['cost']) for n in ('P02','P05','P08') for q in Q[:-1]]
    check(all(abs(float(g['P00',q,8]['cost'])-ref['P00',8])<=EPS for q in Q),'P00')
    print('PASS: 200 open-grid paths, 40 extra S4/S8 phase identities, 4 analytic extrema, 1801 angles')
    print('largest control error',max(x['max_abs_error'] for x in controls))
    print('S8 off-integer transitions, decreases and ties',sum(d>EPS for d in ds),sum(abs(d)<=EPS for d in ds))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('calibration',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    main(args.calibration,args.out)
