#!/usr/bin/env python3
"""Resolve the post hoc integer brackets independently of the coarser analysis."""
from collections import Counter
import json
import math
from pathlib import Path
from statistics import median
import sys
from analyze import check,load_runs,pair_groups,rows,table,BOTH,KS


def main(root):
    tables=root/'tables'
    follow=load_runs(root/'followup/runs.csv')
    exact=load_runs(root/'refine/runs.csv')
    scan=pair_groups(exact, sorted({key[:4] for key in exact}))
    table(tables/'integer_scan.csv', scan)
    target=[r for r in rows(tables/'forecast.csv') if r['mode']=='prospective']
    results=[]
    visited=set()
    for row in target:
        e,b=float(row['e']),int(row['b'])
        lo,hi=int(row['lower']),int(row['upper'])
        for t in range(lo,hi+1):
            for k in KS:
                for m in BOTH:
                    key=('work',e,b,t,m,k)
                    visited.add(key)
                    check(key in exact and exact[key]['status']=='ok', f'Unscored {key}')
                    if t in (lo,hi):
                        check(exact[key]==follow[key], f'Anchor disagrees {key}')
        seq=[r for r in scan if (r['e'],r['b'])==(e,b)]
        idx=next(j for j,q in enumerate(seq) if q['median_winner']=='verlet')
        check(idx>0,'Missing left anchor')
        lower,upper=seq[idx-1:idx+1]
        l,h=lower['t'],upper['t']
        y,z=lower['ratio_rk4_verlet'],upper['ratio_rk4_verlet']
        check(l+1==h and y<=1.05<z, f'Invalid bracket {e} {b}')
        est=l*(h/l)**(math.log(1.05/y)/math.log(z/y))
        v,r=[median(float(follow['work',e,b,10,m,k]['phase_rms']) for k in KS) for m in BOTH]
        simple=10*1.05*v/r
        prediction=float(row['predicted'])
        results.append(dict(e=e,b=b,first_scan=lo,last_scan=hi,lower=l,upper=h,
                            later_rk4=sum(q['median_winner']=='rk4' for q in seq[idx+1:]),
                            later_close=sum(q['median_winner']=='close' for q in seq[idx+1:]),
                            interpolated=est,energy=prediction,simple=simple,
                            inside_energy=int(l<=prediction<=h),inside_simple=int(l<=simple<=h),
                            energy_error=prediction/est-1,simple_error=simple/est-1,
                            coarse_estimate=float(row['interpolated'])))
    check(set(exact)==visited, 'Refinement coverage')
    table(tables/'refined.csv', results)
    summary=dict(attempts=len(visited),status=dict(Counter(r['status'] for r in exact.values())),
                 brackets=len(results),winner_changes=sum(r['later_rk4'] for r in results),
                 returns_to_close=sum(r['later_close'] for r in results),
                 energy_closer=sum(abs(r['energy_error'])<abs(r['simple_error']) for r in results),
                 simple_closer=sum(abs(r['simple_error'])<abs(r['energy_error']) for r in results))
    for m in ('energy','simple'):
        errs=[r[m+'_error'] for r in results]
        summary[m]=dict(median_abs=median(map(abs,errs)),max_abs=max(map(abs,errs)),
                        median_signed=median(errs),late=sum(x>0 for x in errs),
                        inside_integer=sum(r['inside_'+m] for r in results))
    text=json.dumps(summary,sort_keys=True,indent=2,allow_nan=False)
    (tables/'refinement.json').write_text(text+'\n',encoding='utf-8')
    print(text)


if __name__=='__main__':
    if len(sys.argv)!=2:
        sys.exit('Usage: python3 tools/refinement.py STUDY_DIRECTORY')
    main(Path(sys.argv[1]))
