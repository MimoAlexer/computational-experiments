"""Prespecified cell means, paired comparisons, sensitivity and bias decomposition."""
import csv
from collections import defaultdict
from math import sqrt, isclose, isfinite
from pathlib import Path
from statistics import fmean as mean, median
import sys

METHODS = ('nearest', 'white', 'bayer', 'blue')
PIPES = ('linear', 'srgb')
STAGES = ('native', 'box', 'recode')
SHALLOW = ('shadow', 'midtone')
FIELDS = 'bias mse low mid high peak code_bias code_mse fixed32 hann32'.split()
DIAGS = 'split_fraction split_up_fraction delta_balanced delta_other delta_total exact_half_fraction even_delta_total'.split()


def load(file):
    with file.open(newline='', encoding='utf8') as f:
        return list(csv.DictReader(f))


def save(file, records):
    with file.open('w', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(records)


def groups(records, *keys):
    answer = defaultdict(list)
    for r in records:
        answer[tuple(r[k] for k in keys)].append(r)
    return answer


def read_pass(root, p):
    rows = load(root / p / 'metrics.csv')
    checks = load(root / p / 'blocks.csv')
    counts = {'main': 240, 'sensitivity': 448, 'holdout': 16}
    assert len(rows) == counts[p] * 24 and len(checks) * 3 == len(rows)
    assert len({(r['id'], r['stage']) for r in rows}) == len(rows)
    blocks = {r['id']:r for r in checks}
    for r in rows:
        for key in FIELDS + ['parseval_abs','ref_min','ref_max']:
            r[key] = float(r[key])
            assert isfinite(r[key])
        for key in ('seed','angle','x','y','mask','n'):
            r[key] = int(r[key])
        assert r['parseval_abs'] < 2e-10 and 0 < r['ref_min'] < r['ref_max'] < 255
        assert isclose(r['mse'], r['bias']**2+r['low']+r['mid']+r['high'], abs_tol=2e-10)
        assert 0 < r['peak'] <= 1 and r['fixed32']+1e-13 >= r['low']
        if r['stage'] == 'native':
            assert r['fixed32'] == r['low'] and r['n'] == 512
        else:
            assert r['n'] == 256
        if r['stage'] == 'recode':
            d = blocks[r['id']]
            assert int(d['blocks']) == 65536
            for k in ('delta_balanced','delta_other','delta_total','even_delta_total'):
                r[k] = float(d[k])
            r['split_fraction'] = int(d['balanced']) / 65536
            r['split_up_fraction'] = int(d['up_balanced']) / 65536
            r['exact_half_fraction'] = int(d['exact_half']) / 65536
            assert abs(r['delta_total']-r['delta_balanced']-r['delta_other']) < 2e-12
    for g in groups(rows,'id').values():
        a,b,c = sorted(g,key=lambda r:STAGES.index(r['stage']))
        assert abs(a['bias']-b['bias']) < 1e-10 and b['mse'] <= a['mse'] + 1e-11
        assert abs(c['code_bias']-b['code_bias']-c['delta_total']) < 2e-10
    print(p,len(rows),'measurements, max Parseval gap',format(max(r['parseval_abs'] for r in rows),'.3g'),
          'range U',format(min(r['ref_min'] for r in rows),'.5f'),format(max(r['ref_max'] for r in rows),'.5f'))
    return rows


def average(g, keys):
    return {k:mean(r[k] for r in g) for k in keys}


def panel(dest, rows, name):
    keys = ('scene','pipe','stage','method')
    out, diag, tests = [], [], []
    for ks, g in groups(rows,*keys).items():
        base = dict(zip(keys,ks))
        assert len(g) == (16 if name=='holdout' else 80)
        assert len({(r['seed'],r['angle']) for r in g})==len(g)
        agg=average(g,FIELDS)
        out.append({**base, 'n_frames':len(g), **agg, 'rmse':sqrt(agg['mse']),
                    'mean_abs_frame_bias':mean(abs(r['bias']) for r in g),
                    'max_abs_frame_bias':max(abs(r['bias']) for r in g)})
        if base['stage']=='recode':
            diag.append({**base, **average(g,DIAGS)})
    save(dest / (name+'_means.csv'),out)
    save(dest / (name+'_splits.csv'),diag)
    for (scene,pipe,stage),g in groups(rows,'scene','pipe','stage').items():
        if scene=='steep':
            continue
        specifications=[('H2','fixed32','blue','white','<'),('H2_Hann','hann32','blue','white','<')]
        if stage=='native':
            for m in METHODS[1:]:
                specifications += [('H1','low',m,'nearest','<'),('H1','mse',m,'nearest','>')]
            for m in ['white','blue']:
                specifications.append(('H3','peak','bayer',m,'>'))
        for label,k,left,right,direction in specifications:
            def effect(method):
                return {seed:mean(r[k] for r in rset if r['method']==method)
                        for (seed,),rset in groups(g,'seed').items()}
            x,y=effect(left),effect(right)
            assert set(x)==set(y)==set(range(16))
            cmp = (lambda a,b:a<b) if direction=='<' else (lambda a,b:a>b)
            u,v=mean(x.values()),mean(y.values())
            tests.append(dict(test=label,scene=scene,pipe=pipe,stage=stage,metric=k,left=left,
                              relation=direction,right=right,left_mean=u,right_mean=v,
                              ratio=u/v,passes=int(cmp(u,v)),seeds_passing=sum(cmp(x[i],y[i]) for i in x),
                              n_seeds=len(x)))
    save(dest / (name+'_tests.csv'),tests)
    for label in ('H1','H2','H2_Hann','H3'):
        t=[r for r in tests if r['test']==label]
        print(name,label,sum(r['passes'] for r in t),'of',len(t))
    return out


def sensitivity(dest, main, added):
    keys=('scene','pipe','stage','method')
    rows=[]
    for experiment in ('rotation','crop','phase'):
        a=[r for r in main if r['scene'] in SHALLOW and (experiment=='rotation' or r['angle']==15)]
        a+=[r for r in added if r['group']==experiment]
        for k,g in groups(a,*keys).items():
            byseed=groups(g,'seed')
            assert len(byseed)==16
            assert all(len(s)==(5 if experiment=='rotation' else 8) for s in byseed.values())
            for field in ('fixed32','hann32','mse','peak','bias','code_bias','high'):
                spreads=[]; relative=[]
                for subset in byseed.values():
                    values=[r[field] for r in subset]
                    span=max(values)-min(values)
                    spreads.append(span)
                    relative.append(span/mean(values) if field not in ['bias','code_bias'] else 0)
                rows.append(dict(experiment=experiment,**dict(zip(keys,k)),metric=field,
                         median_span=median(spreads),max_span=max(spreads),
                         median_span_over_mean=median(relative) if field not in ['bias','code_bias'] else '',
                         seeds=len(byseed)))
    save(dest/'sensitivity.csv',rows)
    keys=('scene','pipe','stage','method','angle')
    save(dest/'angles.csv',[{**dict(zip(keys,k)),**average(g,FIELDS)}
                            for k,g in groups(main,*keys).items()])


def mask_summary(root,dest):
    m=load(root/'mask_checks.csv')
    assert len(m)==84
    result=[]
    for (mask,k),g in groups(m,'mask','eighths').items():
        d={r['pattern']:r for r in g}
        assert all(int(r['on'])==int(k)*512 for r in g)
        result.append(dict(mask=int(mask),coverage=int(k)/8,
                           blue_to_shuffled_low=float(d['blue']['low'])/float(d['shuffle']['low']),
                           blue_peak=float(d['blue']['peak']),shuffle_peak=float(d['shuffle']['peak']),
                           bayer_peak=float(d['bayer']['peak'])))
    save(dest/'mask_comparison.csv',result)
    print('Blue/shuffle low range', min(r['blue_to_shuffled_low'] for r in result),
          max(r['blue_to_shuffled_low'] for r in result))


def main(root,mode):
    dest=root/'summary'
    dest.mkdir(exist_ok=True)
    if mode=='primary':
        mask_summary(root,dest)
        table=read_pass(root,'main')
        panel(dest,table,'main')
        sensitivity(dest,table,read_pass(root,'sensitivity'))
    elif mode=='held':
        panel(dest,read_pass(root,'holdout'),'holdout')
    else:
        raise ValueError('Specify primary or held')


if __name__=='__main__':
    main(Path(sys.argv[1]),sys.argv[2])
