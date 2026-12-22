#!/usr/bin/env python3
"""Tabulate the frozen contrasts from full, successfully audited panels."""
import argparse
from statistics import fmean,median
from pathlib import Path
from calibration import rows,write,positive,K,Q,EPS,check


def comparison(a,b):
    # a = widening, b = refinement. Positive values favor widening.
    margin=b['L']-a['L']
    decision='tie' if abs(margin)<=EPS else ('wider' if margin>0 else 'finer')
    return dict(id=a['id'],k_base=b['k'],q_base=a['q'],k_wide=a['k'],q_fine=b['q'],
                L_wide=a['L'],L_fine=b['L'],advantage_pp=positive(100*margin/a['E']),
                decision=decision,turns_wide=a['turns'],turns_fine=b['turns'],
                settled_wide=a['settled'],settled_fine=b['settled'],
                attempts_wide=a['attempts'],attempts_fine=b['attempts'])


def paired_summary(data):
    return dict(pairs=len(data),wider=sum(r['decision']=='wider' for r in data),
                ties=sum(r['decision']=='tie' for r in data),
                finer=sum(r['decision']=='finer' for r in data),
                mean_advantage_pp=fmean(r['advantage_pp'] for r in data),
                median_attempts_wide=median(r['attempts_wide'] for r in data),
                median_attempts_fine=median(r['attempts_fine'] for r in data),
                median_settled_wide=median(r['settled_wide'] for r in data),
                median_settled_fine=median(r['settled_fine'] for r in data))


def main(raw,out):
    cases={a['id']:a['split'] for a in rows('protocol/cases.csv')}
    held=[key for key,val in cases.items() if val=='held']
    check(len(held)==12 and len(cases)==26, 'case counts')
    allg,allr,audits=({},{},[])
    for split in ['calibration','held']:
        folder=raw/split
        allg.update({(a['id'],int(a['q']),int(a['k'])):a for a in rows(folder/'grid.csv')})
        allr.update({(a['id'],int(a['k'])):a for a in rows(folder/'reference.csv')})
        audits.extend(rows(folder/'audit.csv'))
    check(len(allg)==520 and len(allr)==130 and len(audits)==650,'full matrix')
    check(all(r['optimum_method'] for r in audits),'run oracle with --all-grids')
    # The detailed audit already tests these independently. Retain maxima.
    stats=dict(grid_rows=len(allg),reference_rows=len(allr),witnesses=len(audits),
               segments=sum(int(a['segments']) for a in audits),
               bellman_ford=sum('bellman_ford' in a['optimum_method'] for a in audits),
               floyd_warshall=sum('floyd_warshall' in a['optimum_method'] for a in audits),
               free_closed_form=sum('closed_form' in a['optimum_method'] for a in audits),
               settled_deltas=sum(int(a['settled_delta'])!=0 for a in audits if a['kind']=='grid'))
    for key in ['length_abs_error','cost_abs_error','optimum_abs_error','max_prefix_abs_error']:
        stats['max_'+key]=max(float(a[key]) for a in audits if a[key])
    write(out/'audit_summary.csv',[stats])
    g={}
    for case,split in cases.items():
        e=float(allr[case,0]['cost'])
        for k in K:
            s=float(allr[case,k]['cost'])
            for q in Q:
                a=allg[case,q,k]
                length=float(a['cost'])
                g[case,q,k]=dict(id=case,split=split,q=q,k=k,E=e,S=s,L=length,
                    total_pct=positive(100*(length-e)/e),
                    directional_pp=positive(100*(s-e)/e),
                    grid_pp=positive(100*(length-s)/e),
                    turns=int(a['turns']),settled=int(a['settled']),attempts=int(a['attempts']),
                    steps=len(a['path'].split())-1)
    write(out/'all_cases.csv',g.values())
    summary={}
    for k in K:
        for q in Q:
            sub=[g[n,q,k] for n in held]
            summary[k,q]=dict(k=k,q=q,n=len(sub),
                mean_pct=fmean(a['total_pct'] for a in sub),
                median_pct=median(a['total_pct'] for a in sub),
                max_pct=max(a['total_pct'] for a in sub),
                mean_directional_pp=fmean(a['directional_pp'] for a in sub),
                mean_grid_pp=fmean(a['grid_pp'] for a in sub),
                median_turns=median(a['turns'] for a in sub),
                median_settled=median(a['settled'] for a in sub),
                median_attempts=median(a['attempts'] for a in sub),
                zero_residual=sum(abs(a['L']-a['S'])<=EPS for a in sub))
    write(out/'held_summary.csv',summary.values())
    leaves=[]
    for n in held:
        eu=allr[n,0]
        row=dict(id=n,E=eu['cost'],E_turns=eu['turns'],E_settled=eu['settled'],pairs=eu['pairs'])
        for k in K:
            a,b=g[n,1,k],g[n,16,k]
            row.update({f'k{k}_coarse_pct':a['total_pct'],f'k{k}_fine_pct':b['total_pct'],
                        f'k{k}_directional_pp':b['directional_pp'],f'k{k}_fine_grid_pp':b['grid_pp']})
        leaves.append(row)
    write(out/'held_cases.csv',leaves)
    comparisons=[]
    cross=[]
    sums={}
    for k in K[:-1]:
        part=[]
        for q in Q[:-1]:
            perq=[comparison(g[n,q,2*k],g[n,2*q,k]) for n in held]
            part+=perq
            sums[k,q]=dict(k_base=k,k_wide=k*2,q_base=q,**paired_summary(perq))
        sums[k,0]=dict(k_base=k,k_wide=k*2,q_base='all',**paired_summary(part))
        comparisons+=part
    for n in held:
        for q in Q:
            cross.append(comparison(g[n,1,16],g[n,q,8]))
    check(len(comparisons)==144 and len(cross)==60, 'pair counts')
    write(out/'pairs.csv',comparisons)
    write(out/'pair_summary.csv',sums.values())
    write(out/'crossover.csv',cross)
    write(out/'crossover_summary.csv',[dict(q=q,**paired_summary([a for a in cross if a['q_fine']==q])) for q in Q])
    # Count inequalities independently of the oracle's own assertions.
    monotone=[]
    for axis,pairs in [
        ('grid',[(g[n,q,k],g[n,2*q,k]) for n in cases for k in K for q in Q[:-1]]),
        ('stencil',[(g[n,q,k],g[n,q,2*k]) for n in cases for k in K[:-1] for q in Q])]:
        monotone.extend(r['L']>=s['L']-EPS for r,s in pairs)
        check(all(monotone),axis)
        print(axis,'monotonic comparisons',len(pairs))
    off=[g[n,q,8]['L']-g[n,2*q,8]['L'] for n in ('P02','P05','P08') for q in Q[:-1]]
    ratio=summary[8,16]['median_settled']/summary[8,1]['median_settled']
    retained=summary[8,16]['mean_pct']/summary[8,1]['mean_pct']
    pred=[]
    def add(name,hypothesis,val,ok):
        pred.append(dict(id=name,prediction=hypothesis,observed=val,met='yes' if ok else 'no'))
    free=[a for a in g.values() if a['split']=='control']
    peaks=rows(out/'extrema.csv')
    add('1','All 200 free lengths agree, with aligned and peak checks in calibration',len(free),len(free)==200 and all(abs(a['L']-a['S'])<=EPS for a in free) and len(peaks)==4)
    add('2a','E <= S <= L for all grid paths',520,all(a['E']<=a['S']+EPS and a['S']<=a['L']+EPS for a in g.values()))
    add('2b','Nested refinements never increase length',len(monotone),all(monotone))
    add('2c','Off-integer S8 has at least one strict decrease',sum(d>EPS for d in off),any(d>EPS for d in off))
    add('2d','Off-integer S8 has at least one plateau',sum(abs(d)<=EPS for d in off),any(abs(d)<=EPS for d in off))
    add('2e','P00 S8 has zero grid residual',max(g['P00',q,8]['grid_pp'] for q in Q),
        all(abs(g['P00',q,8]['S']-g['P00',q,8]['L'])<=EPS for q in Q))
    add('3a','Held S8 fine mean > 1%',summary[8,16]['mean_pct'],summary[8,16]['mean_pct']>1)
    add('3b','Held S8 retains at least half of the coarse mean',retained,retained>=0.5)
    add('3c','Held S32 fine mean < 1.5%',summary[32,16]['mean_pct'],summary[32,16]['mean_pct']<1.5)
    add('4a','8 to 16 wins more than 24 of 48',sums[8,0]['wider'],sums[8,0]['wider']>24)
    add('4b','Doubling q beats 16 to 32 at q=1 at least once',sums[16,1]['finer'],sums[16,1]['finer']>=1)
    add('5','S8 median settled multiplier > 100',ratio,ratio>100)
    write(out/'predictions.csv',pred)
    print('audit',stats)
    print('held S8 retention',retained,'settled multiplier',ratio)
    for r in pred:
        print('met' if r['met']=='yes' else 'miss',r['id'],r['prediction'],r['observed'])


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('raw',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    main(args.raw,args.out)
