#!/usr/bin/env python3
"""Long-window cross-check using the independent complex arithmetic solver."""
from pathlib import Path
from statistics import median
from collections import Counter
from math import remainder
import sys
import cmath
from independent import read,require,replay,close,STATE,SCORES,exact,advance,invariants,P


def guard_replay(r):
    arm,m,e,k,b,t=(r['arm'],r['method'],float(r['e']),int(r['k']),int(r['b']),int(r['t']))
    h=P*t/(b*t-1) if (m,arm)==('verlet','work') else P/(b/4 if m=='rk4' and arm=='work' else b)
    n=int(r['steps_planned'])
    z,v,_=exact(e,P*k/8)
    increment=0.
    for i in range(n+1):
        H,L=invariants(z,v,e)
        rate=h*(z.conjugate()*v).imag/(abs(z)**2)
        reason=('nonnegative_energy' if H>=1 else 'orientation' if L<=-1 else
                'rate' if rate>=P/4 else 'angle' if abs(increment)>=P/4 else '')
        if reason:
            require(i==int(r['steps']) and reason==r['status'], f'Guard mismatch at {r}')
            return
        if i<n:
            old=z
            z,v=advance(m,z,v,h)
            increment=cmath.phase(z/old)
    raise ValueError(f'Missing guard in {r}')


def check_samples(path):
    n=0
    pos=ang=0.
    for r in read(path/'samples.csv'):
        mean=(int(r['k'])/8+float(r['periods']))*P
        ref=exact(float(r['e']),mean)[0]
        supplied=complex(float(r['x_exact']),float(r['y_exact']))
        numeric=complex(float(r['x']),float(r['y']))
        pos=max(pos,abs(ref-supplied))
        ang=max(ang,abs(remainder(cmath.phase(numeric/ref)/P-float(r['phase_error']),1.)))
        n+=1
    require(n>0 and max(pos,ang)<2e-11,'Trace reference mismatch')
    print(f'{n} stored samples, max reference position discrepancy {pos:.3e}, '
          f'max phase discrepancy modulo one turn {ang:.3e}')


def check_high_e(path):
    count=0
    worst=0.
    for r in read(path/'runs.csv'):
        case=(r['arm'],r['method'],float(r['e']),int(r['k']),int(r['b']),int(r['t']))
        a,m,e,k,b,t=case
        if (e,b,t)!=(.8,1024,1) or r['status']!='ok':
            continue
        vals=replay(*case)
        for f,v in zip(STATE+SCORES,vals):
            worst=max(worst,close(float(r[f]),v,2e-10,f'High eccentricity {case} {f}'))
        count+=1
    require(count>=32,'Too few high-eccentricity checks')
    print(f'{count} independent e=0.8 one-period replays, max absolute discrepancy {worst:.3e}')


def main(path):
    check_samples(path)
    check_high_e(path)
    done=[]
    worst=phase_max=0.
    checked=Counter()
    groups={}
    for r in read(path/'runs.csv'):
        arm,m,e,k,b,t=(r['arm'],r['method'],float(r['e']),int(r['k']),int(r['b']),int(r['t']))
        case=arm,m,e,k,b,t
        if r['status']!='ok':
            # Match both the reason and first triggering step, even for late stops.
            guard_replay(r)
            checked[r['status']]+=1
            continue
        if (e,b,t)!=(.3,256,1000) or m not in ('rk4','verlet'):
            continue
        values=dict(zip(STATE+SCORES,replay(*case)))
        for f,v in values.items():
            delta=close(float(r[f]),v,2e-7,f'Long replay {case}, {f}')
            worst=max(worst,delta)
            if f.startswith('phase'):
                phase_max=max(phase_max,delta)
        groups[arm,k,m]=values
        done.append(case)
    require(len(done)==len(set(done))==32,'Long-window replay design incomplete')
    require(checked['nonnegative_energy'] and checked['rate'],'Missing failure replays')
    for arm in ('step','work'):
        for k in range(8):
            v,r=[groups[arm,k,m] for m in ('verlet','rk4')]
            require((v['phase_rms']<r['phase_rms'])==(arm=='work'),'Long phase rank')
            if arm=='work':
                require(abs(remainder(v['phase_end'],1))>abs(remainder(r['phase_end'],1)),
                        'Unexpected wrapped rank')
                require(r['pos_end']<v['pos_end'],'Unexpected endpoint rank')
        for method in ('verlet','rk4'):
            value=median(groups[arm,k,method]['phase_rms'] for k in range(8))
            print(f'{arm} {method} independently replayed RMS median {value:.10g}')
    print(f'{len(done)} independent 1000-period replays, max abs discrepancy {worst:.3e}, '
          f'max phase discrepancy {phase_max:.3e} turns')
    print('All primary guards independently reproduced',dict(checked))


if __name__=='__main__':
    if len(sys.argv)!=2:
        sys.exit('Usage: python3 tools/longcheck.py OUTPUT_DIR')
    main(Path(sys.argv[1]))
