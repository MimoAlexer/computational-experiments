#!/usr/bin/env python3
"""Independent, step-resolved detail for Figure 3. Compare with Rust period bins."""
import csv
import math
import sys
from pathlib import Path
from independent import P,advance,exact,invariants,read,require,close


def main(directory):
    cycle_rows={(r['method'],int(r['period'])):r for r in read(directory/'raw/cycles.csv')
                if r['arm']=='work' and r['e']=='0.3' and r['k']=='1' and r['b']=='256'
                and r['t']=='1000' and r['method'] in ('verlet','rk4') and int(r['period'])<=2}
    require(len(cycle_rows)==4,'Missing early cycles')
    out=directory/'tables/within.csv'
    discrepancy=0.
    with out.open('x',encoding='utf-8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['method','step','periods','energy_error','angular_error'])
        for method,n in [('verlet',255999),('rk4',64000)]:
            h=P*1000/n
            z,v,_=exact(.3,P/8)
            w.writerow([method,0,0,*invariants(z,v,.3)])
            steps=0
            for period in (1,2):
                values=[]
                while (steps+1)*1000<=period*n:
                    z,v=advance(method,z,v,h)
                    steps+=1
                    en,ang=invariants(z,v,.3)
                    values.append((en,ang))
                    w.writerow([method,steps,steps*1000/n,en,ang])
                expected=cycle_rows[method,period]
                for q,vs in zip(('energy','angular'),zip(*values)):
                    for stat,val in [('lo',min(vs)),('hi',max(vs)),('mean',math.fsum(vs)/len(vs))]:
                        err=close(float(expected[q+'_'+stat]),val,3e-13,f'{method} {period} {q} {stat}')
                        discrepancy=max(err,discrepancy)
    print(f'Independent first two periods, 24 bin statistics, max discrepancy {discrepancy:.3e}')


if __name__=='__main__':
    if len(sys.argv)!=2:
        sys.exit('Usage: python3 tools/within.py STUDY_DIRECTORY')
    main(Path(sys.argv[1]))
