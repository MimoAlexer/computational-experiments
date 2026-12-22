#!/usr/bin/env python3
"""Generate the study tables with only the Python standard library.

    python3 tools/analyze.py STUDY_DIRECTORY
Directory must contain the raw, dense and followup subdirectories.
"""
import csv
import itertools as it
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

ARMS = ('step', 'work')
METHODS = ('explicit', 'symplectic', 'verlet', 'rk4')
ECC = (0., .3, .6, .8)
BS = (128, 256, 512, 1024)
TS = (1, 10, 100, 1000)
KS = tuple(range(8))
BOTH = ('verlet', 'rk4')


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f):
            check(None not in row and None not in row.values(), f'Malformed row in {path}')
            yield row


def table(path, records):
    with path.open('x', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, list(records[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


def load_runs(path, rate=32):
    g = {}
    for r in rows(path):
        a, m = r['arm'], r['method']
        e, k, b, t = float(r['e']), int(r['k']), int(r['b']), int(r['t'])
        key = a, e, b, t, m, k
        check(key not in g, f'Duplicate {key}')
        g[key] = r
        n = b*t
        if a == 'work':
            n = n // 4 if m == 'rk4' else n - int(m == 'verlet')
        steps = int(r['steps'])
        calls = lambda x: 4*x if m == 'rk4' else x + int(m == 'verlet')
        check(int(r['steps_planned']) == n and int(r['calls_planned']) == calls(n)
              and int(r['calls']) == calls(steps) and 0 <= steps <= n, f'Budget {key}')
        if a == 'work':
            check(calls(n) == b*t, f'Unmatched work {key}')
        status = r['status']
        if status == 'ok':
            check(int(r['samples']) == t*rate and steps == n, f'Incomplete {key}')
            for q in ('phase', 'energy', 'angular'):
                peak = float(r[q+'_max'])
                check(math.isfinite(peak) and abs(float(r[q+'_end'])) <= peak+1e-14,
                      f'Invalid {q} extrema at {key}')
            for q in ('energy', 'angular'):
                check(float(r[q+'_max']) == max(abs(float(r[q+'_min_signed'])),
                                                 abs(float(r[q+'_max_signed']))),
                      f'Invalid signed extrema {key}')
                check(diagnostic(r, q, t) == r[q+'_class'], f'Classification {q} {key}')
        else:
            check(not any(r[f] for f in ('phase_rms','phase_end','pos_end',
                    'energy_class','angular_class','energy_max','angular_max')), f'Failed score {key}')
            if status == 'nonnegative_energy':
                x,y,u,v = (float(r[p]) for p in ('x','y','vx','vy'))
                check((u*u+v*v)*math.hypot(x,y) >= 2-1e-12, f'Stop reason {key}')
            if status == 'rate':
                check(float(r['max_local_rad']) >= math.pi/2, f'Rate guard {key}')
    return g


def diagnostic(r, q, t):
    if t < 10:
        return 'short'
    p, s, d, amp, f, l = (float(r[q+'_'+n]) for n in
                            ('max','span','decile','range','slope_first','slope_last'))
    if p <= 1e-11:
        return 'floor'
    steady = max(abs(s),abs(d)) <= max(1e-11,amp/4)
    same_sign = min(s,d,f,l)>0 or max(s,d,f,l)<0
    if same_sign and min(abs(s),abs(d)) > max(1e-11,2*amp):
        return 'drift'
    return 'oscillatory' if steady else 'mixed'


def decision(x,y,a='verlet',b='rk4'):
    if x is None or y is None:
        return 'unresolved'
    if abs(x-y) <= max(1e-11,.05*min(x,y)):
        return 'close'
    return a if x<y else b


def score(r):
    return float(r['phase_rms']) if r['status']=='ok' else None


def med(values):
    values = list(values)
    return median(values) if values else None


def stats(values):
    v = list(values)
    return (median(v),min(v),max(v)) if v else (None,None,None)


def group(g, key):
    a,e,b,t = key
    batches = {m: [g[a,e,b,t,m,k] for k in KS] for m in METHODS}
    valid = {m: {k for k, r in enumerate(rs) if score(r) is not None} for m,rs in batches.items()}
    sums = []
    for m, rs in batches.items():
        hits = [r for r in rs if score(r) is not None]
        base = dict(arm=a,e=e,b=b,t=t,method=m,complete=len(hits),attempted=8)
        base.update({x:sum(r['status']==x for r in rs) for x in
                     ('nonfinite','singular','nonnegative_energy','orientation','rate','angle')})
        for metric in ('phase_rms','phase_end','phase_max','pos_end','energy_end','energy_max',
                       'energy_span','energy_decile','energy_range','angular_end','angular_max',
                       'angular_span','angular_decile','angular_range'):
            for stat, value in zip(('median','min','max'),stats(float(r[metric]) for r in hits)):
                base[metric+'_'+stat] = value
        for q in ('energy','angular'):
            counts = Counter(r[q+'_class'] for r in hits)
            for c in ('short','floor','oscillatory','mixed','drift'):
                base[q+'_'+c] = counts[c]
        sums.append(base)
    # Rank separately within each completion stratum using only starts shared
    # by that stratum's methods, then order strata by decreasing count.
    ranking = []
    first = 1
    for n in sorted({len(s) for s in valid.values()}, reverse=True):
        candidates = [m for m in METHODS if len(valid[m])==n]
        common = sorted(set.intersection(*(valid[m] for m in candidates)))
        medians = {m:med(score(batches[m][k]) for k in common) for m in candidates}
        for m in candidates:
            rank = first+sum(v<medians[m] for v in medians.values()) if common else None
            ranking.append(dict(arm=a,e=e,b=b,t=t,method=m,complete=n,
                                common_k=' '.join(map(str,common)),shared=len(common),
                                shared_median=medians[m],rank=rank))
        first += len(candidates)
    return sums, ranking


def all_pairs(g, out):
    names = list(it.combinations(METHODS,2))
    pairs, index = [], {}
    for (a,e,b,t,k),(m,n) in it.product(it.product(ARMS,ECC,BS,TS,KS), names):
        r1, r2 = g[a,e,b,t,m,k],g[a,e,b,t,n,k]
        x,y = score(r1),score(r2)
        win = decision(x,y,m,n)
        pairs.append(dict(arm=a,e=e,b=b,t=t,k=k,first=m,second=n,status_first=r1['status'],
                          status_second=r2['status'],rms_first=x,rms_second=y,winner=win))
        index[a,e,b,t,k,m,n]=win
    table(out/'pairs.csv',pairs)
    changes = []
    for m,n in names:
        def transition(axis,u,v,conditions):
            # Count unavailable pairs before examining complete results.
            counts = Counter()
            for key in it.product(*conditions):
                def get(level):
                    a,e,b,t,k = key
                    args = [a,e,b,t,k]
                    args[axis] = level
                    return index[(*args,m,n)]
                first,last = get(u), get(v)
                if 'unresolved' in (first,last):
                    counts['unresolved'] += 1
                elif 'close' in (first,last):
                    counts['close'] += 1
                elif first == last:
                    counts['same'] += 1
                else:
                    counts['forward' if first==m else 'reverse'] += 1
            return dict(first=m,second=n,axis=('arm','e','b','t','k')[axis],
                        source=u,target=v,attempted=sum(counts.values()),
                        complete=sum(counts.values())-counts['unresolved'],
                        unresolved=counts['unresolved'],near_tie=counts['close'],
                        same_winner=counts['same'],first_to_second=counts['forward'],
                        second_to_first=counts['reverse'])
        for axis, seq in [(0, ARMS),(1,ECC),(2,BS),(3,TS)]:
            for u,v in it.combinations(seq,2):
                cond=[ARMS,ECC,BS,TS,KS]
                cond[axis]=[None]
                changes.append(transition(axis,u,v,cond))
    table(out/'transitions.csv',changes)
    return index


def pair_groups(g, keys):
    comparisons = []
    for a,e,b,t in keys:
        samples = [(score(g[a,e,b,t,'verlet',k]),score(g[a,e,b,t,'rk4',k])) for k in KS]
        choices = [decision(x,y) for x,y in samples]
        xs = [x for x,y in samples if x is not None and y is not None]
        ys = [y for x,y in samples if x is not None and y is not None]
        v,r = med(xs),med(ys)
        comparisons.append(dict(arm=a,e=e,b=b,t=t,paired=len(xs),verlet_median=v,rk4_median=r,
                                ratio_rk4_verlet=r/v if v else None,median_winner=decision(v,r),
                                verlet_wins=choices.count('verlet'),rk4_wins=choices.count('rk4'),
                                close=choices.count('close'),unresolved=choices.count('unresolved'),
                                by_start=''.join({'verlet':'V','rk4':'R','close':'=','unresolved':'X'}[w] for w in choices)))
    return comparisons

def forecasts(g, out):
    ts = list(range(1,11))
    while math.ceil(1.25*ts[-1])<=2048:
        ts.append(math.ceil(1.25*ts[-1]))
    expected = {('work',e,b,t,m,k) for e,b,t,m,k in it.product(
        (.15,.25,.35,.45,.55),(256,384,512),ts,BOTH,KS)}
    expected.update(('work',.3,256,t,m,k) for t,m,k in it.product(range(1,81),BOTH,KS))
    check(set(g)==expected, 'Follow-up grid')
    keys=sorted({k[:4] for k in g})
    series=pair_groups(g,keys)
    table(out/'horizons.csv',series)
    results=[]
    for e,b in sorted({(s['e'],s['b']) for s in series}):
        seq=[s for s in series if s['e']==e and s['b']==b]
        train=next(s for s in seq if s['t']==10)
        check(train['paired']==8, 'Missing estimation data')
        d=median(abs(float(g['work',e,b,10,'rk4',k]['energy_span']))/9 for k in KS)
        a=train['verlet_median']/10
        f=math.sqrt((1+e*e/2)/(1-e*e)**1.5)
        pred=1.05*4*math.sqrt(5)*a/(3*f*d)
        observed=[j for j,s in enumerate(seq) if s['paired']==8 and s['median_winner']=='verlet']
        j=observed[0] if observed else None
        lo=hi=interp=inside=err=None
        if j is not None and j>0 and seq[j-1]['paired']==8:
            last,current=seq[j-1],seq[j]
            lo,hi=last['t'],current['t']
            y0,y1=last['ratio_rk4_verlet'],current['ratio_rk4_verlet']
            check(y0<=1.05<y1, 'Crossing not bracketed')
            interp=lo*(hi/lo)**(math.log(1.05/y0)/math.log(y1/y0))
            inside=int(lo<=pred<=hi)
            err=pred/interp-1
        reversals=sum(s['paired']==8 and s['median_winner']=='rk4' for s in seq[j+1:]) if j is not None else 0
        mode=('detail' if e==.3 else 'unresolved' if hi is None else
              'retrospective' if hi<=10 else 'prospective')
        results.append(dict(e=e,b=b,mode=mode,d=d,a=a,angle_factor=f,predicted=pred,
                            lower=lo,upper=hi,inside=inside,interpolated=interp,
                            fractional_error=err,reversals=reversals,
                            incomplete_horizons=sum(s['paired']!=8 for s in seq)))
    table(out/'forecast.csv',results)
    detail=[s for s in series if s['e']==.3]
    firsts=[next((s['t'] for s in detail if s['by_start'][k]=='V'),None) for k in KS]
    prospective=[r for r in results if r['mode']=='prospective']
    errs=[abs(r['fractional_error']) for r in prospective]
    return dict(cases=len(g),status=dict(Counter(r['status'] for r in g.values())),
                detail=next(r for r in results if r['mode']=='detail'),detail_first_by_start=firsts,
                modes=dict(Counter(r['mode'] for r in results)),within_bracket=sum(r['inside'] for r in prospective),
                median_abs_fraction=median(errs),worst_abs_fraction=max(errs),
                total_reversals=sum(r['reversals'] for r in results))


def bias_audit(root, out):
    raw=list(rows(root/'raw/bias.csv'))
    more=list(rows(root/'followup/bias.csv'))
    data={(float(r['e']),int(r['k']),int(r['b'])):r for r in raw+more}
    check(len(data)==144, 'Bias refinement grid')
    reports=[]
    for (e,k,b),r in sorted(data.items()):
        prev=data.get((e,k,b//2))
        pred=float(r['prediction'])
        meas=float(r['phase_end'])
        order=math.log2(abs(float(prev['phase_end'])/meas)) if prev else None
        error=meas/pred-1 if pred else None
        other=float(data[e,(-k)%8,b]['phase_end'])
        reports.append(dict(e=e,k=k,b=b,phase_end=meas,prediction=pred,
                            fractional_error=error,order=order,odd=(meas-other)/2,
                            even=(meas+other)/2,even_over_h2=(meas+other)/2/float(r['h'])**2,
                            shifted_max=float(r['max_shifted_distance'])))
    table(out/'bias_test.csv',reports)
    mid=[r for r in reports if r['b']==16384 and r['k']%4]
    ends=[r for r in reports if r['b']==16384 and not r['k']%4]
    failures=[(r['e'],r['k'],r['fractional_error']) for r in mid if abs(r['fractional_error'])>.05]
    return dict(signs=sum(r['prediction']*r['phase_end']>0 for r in mid),
                within_margin=len(mid)-len(failures),misses=failures,
                order_min=min(r['order'] for r in ends),order_max=max(r['order'] for r in ends),
                orders_ok=sum(1.8<=r['order']<=2.2 for r in ends),
                shift_peak=max(r['shifted_max'] for r in reports if r['b']<=16384),
                extended_worst=max(abs(r['fractional_error']) for r in reports
                                   if r['b']==131072 and r['k'] in (3,5)))


def audit_traces(root, g):
    # Recompute finite-window summaries and cumulative RMS from stored full
    # traces. Prefix-only traces of failed runs never enter the comparisons.
    full=defaultdict(list)
    n=0
    for r in rows(root/'raw/cycles.csv'):
        k=(r['arm'],float(r['e']),int(r['b']),int(r['t']),r['method'],int(r['k']))
        if k[3]==1000 and g[k]['status']=='ok':
            full[k].append(r)
        n+=1
    checked=0
    for key, seq in full.items():
        if len(seq)!=1000:
            continue
        check([int(r['period']) for r in seq]==list(range(1,1001)), 'Period index')
        ex=g[key]
        rms=math.sqrt(math.fsum(float(r['phase_rms_period'])**2 for r in seq)/1000)
        check(math.isclose(rms,float(ex['phase_rms']),rel_tol=2e-13,abs_tol=1e-14), 'Cumulative rms')
        for q in ('energy','angular'):
            y=[float(r[q+'_mean']) for r in seq]
            span=math.fsum((i-499.5)*v for i,v in enumerate(y))*999/math.fsum((i-499.5)**2 for i in range(1000))
            decile=(math.fsum(y[-100:])-math.fsum(y[:100]))/100
            amp=median(float(r[q+'_hi'])-float(r[q+'_lo']) for r in seq)
            for field,v in [('span',span),('decile',decile),('range',amp)]:
                check(abs(v-float(ex[q+'_'+field]))<2e-14,f'Refitted {q} {field} {key}')
            checked+=1
    check(checked>0,'No full traces found')
    return dict(cycle_rows=n,refitted_series=checked)


def compare_dense(g,dense,out):
    check(set(g)==set(dense), 'Dense coverage')
    diffs,changed=[],[]
    for key,r in g.items():
        other=dense[key]
        for name in r:
            if name not in ('phase_rms','phase_max','samples'):
                check(r[name]==other[name], f'Dense integration changed {name} {key}')
        if score(r) is not None:
            a,e,b,t,m,k=key
            diffs.append(dict(arm=a,e=e,b=b,t=t,method=m,k=k,
                              rms32=score(r),rms128=score(other),
                              fractional_change=score(other)/score(r)-1))
    table(out/'sampling.csv',diffs)
    for a,e,b,t,k in it.product(ARMS,ECC,BS,TS,KS):
        def outcome(grid):
            return decision(*(score(grid[a,e,b,t,m,k]) for m in BOTH))
        u,v=outcome(g),outcome(dense)
        if u!=v:
            changed.append((a,e,b,t,k,u,v))
    reverse=Counter()
    for e,b,t,k in it.product(ECC,BS,TS,KS):
        first,last=(decision(*(score(dense[a,e,b,t,m,k]) for m in BOTH)) for a in ARMS)
        if {first,last}==set(BOTH):
            reverse[first+' to '+last]+=1
    return dict(median_abs_fraction=median(abs(r['fractional_change']) for r in diffs),
                worst=max(diffs,key=lambda r:abs(r['fractional_change'])),
                changed_decisions=changed,dense_flips=dict(reverse))

def predictions(g,index,bias,out):
    p1=Counter(index['step',e,512,1,k,*BOTH] for e in ECC[:3] for k in KS)
    h=pair_groups(g,[('work',.3,256,t) for t in (1,1000)])
    p2=(h[0]['median_winner']=='rk4' and h[1]['median_winner']=='verlet'
        and h[0]['paired']==h[1]['paired']==8)
    energy=Counter((m,g['work',.3,256,1000,m,k]['energy_class']) for m,k in it.product(BOTH,KS))
    p3a=energy['rk4','drift']==energy['verlet','oscillatory']==8
    labs=[g['step',e,b,1000,m,k] for e,b,m,k in it.product(ECC[:3],BS[1:],('symplectic','verlet'),KS)]
    good=sum(r['status']=='ok' and float(r['angular_max'])<1e-10 for r in labs)
    peak=max(float(r['angular_max']) for r in labs if r['status']=='ok')
    exp=[v for k,v in g.items() if k[4]=='explicit' and v['status']=='ok']
    noninc=sum(int(v['explicit_nonincreasing']) for v in exp)
    steps=sum(int(v['steps']) for v in exp)
    p4=(bias['signs']==bias['within_margin']==18 and bias['orders_ok']==6)
    claims=[
        dict(claim=1,passed=p1['rk4']==24,evidence=f"{p1['rk4']}/24 RK4 wins"),
        dict(claim=2,passed=p2,evidence=' / '.join(f"T={r['t']} {r['paired']}/8 {r['median_winner']}" for r in h)),
        dict(claim=3,passed=p3a and good==144,evidence=f"RK4 drift {energy['rk4','drift']}/8, Verlet oscillatory {energy['verlet','oscillatory']}/8, angular bound {good}/144, peak {peak:.9g}"),
        dict(claim=4,passed=p4,evidence=f"{bias['signs']}/18 signs, {bias['within_margin']}/18 within 5%, {bias['orders_ok']}/6 apsidal orders"),
        dict(claim=5,passed=noninc==0,evidence=f"{noninc} non-increasing of {steps} steps in {len(exp)} completed explicit rows, including duplicate arms")
    ]
    table(out/'claims.csv',claims)
    return claims


def main(root):
    g=load_runs(root/'raw/runs.csv')
    dense=load_runs(root/'dense/runs.csv',128)
    follow=load_runs(root/'followup/runs.csv')
    check(set(g)==set(it.product(ARMS,ECC,BS,TS,METHODS,KS)), 'Primary coverage')
    out=root/'tables'
    out.mkdir()
    keys=list(it.product(ARMS,ECC,BS,TS))
    summaries, ranks=[],[]
    for key in keys:
        s,r=group(g,key)
        summaries.extend(s)
        ranks.extend(r)
    table(out/'summary.csv',summaries)
    table(out/'rankings.csv',ranks)
    index=all_pairs(g,out)
    table(out/'comparison.csv',pair_groups(g,keys))
    status=Counter(r['status'] for r in g.values())
    failed=[r for r in g.values() if r['status']!='ok']
    check(failed,'No failed cases for the observed study')
    table(out/'stops.csv',failed)
    outdata=dict(attempts=len(g),status=dict(status),
                 initial_stops=sum(int(r['steps'])==0 for r in failed),
                 calls=sum(int(r['calls']) for r in g.values()))
    outdata['traces']=audit_traces(root,g)
    outdata['bias']=bias_audit(root,out)
    outdata['forecasts']=forecasts(follow,out)
    outdata['sensitivity']=compare_dense(g,dense,out)
    outdata['claims']=predictions(g,index,outdata['bias'],out)
    for e_set,label in [(ECC,'all'),(ECC[1:],'noncircular')]:
        changes=Counter()
        for e,b,t,k in it.product(e_set,BS,TS,KS):
            u,v=(index[a,e,b,t,k,*BOTH] for a in ARMS)
            changes[u+' to '+v]+=1
        outdata[label+'_cross_arm']=dict(changes)
    wrapped=[]
    for k in KS:
        v,r=[g['work',.3,256,1000,m,k] for m in BOTH]
        wrapped.append(dict(k=k,verlet=float(v['phase_end']),rk4=float(r['phase_end']),
                            wrapped_verlet=math.remainder(float(v['phase_end']),1),
                            wrapped_rk4=math.remainder(float(r['phase_end']),1),
                            position_verlet=float(v['pos_end']),position_rk4=float(r['pos_end'])))
    table(out/'endpoint.csv',wrapped)
    outdata['rk4_wrapped_closer']=sum(abs(r['wrapped_rk4'])<abs(r['wrapped_verlet']) for r in wrapped)
    outdata['rk4_position_closer']=sum(r['position_rk4']<r['position_verlet'] for r in wrapped)
    text=json.dumps(outdata,sort_keys=True,indent=2,allow_nan=False)
    (out/'results.json').write_text(text+'\n',encoding='utf-8')
    for item in outdata['claims']:
        print('Prediction',item['claim'],'supported' if item['passed'] else 'missed',item['evidence'])
    print('Audit complete. Results and tables in',out)


if __name__=='__main__':
    if len(sys.argv)!=2:
        sys.exit('Usage: python3 tools/analyze.py STUDY_DIRECTORY')
    main(Path(sys.argv[1]))
