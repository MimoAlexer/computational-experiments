"""Reconstruct plotted slices and audit every numerical example in the article."""
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median
import sys


def csvread(path):
    with path.open(newline='') as stream:
        yield from csv.DictReader(stream)


def key(r):
    return (r['side'],int(r['n']),int(r['pad']),r['order'],int(r['tile']),int(r['ways']))


def verify(condition, name):
    if not condition:
        raise ValueError('Failed exhibit audit: '+str(name))


def build(path):
    data = defaultdict(dict)
    cells = []
    for r in csvread(path/'contrasts.csv'):
        ph = int(r['phase'])
        k = key(r)
        if int(r['broad']):
            data[k][ph] = r
        if (r['side'],r['order'],r['tile'],r['ways'],r['phase'],r['dense']) == ('B','row','0','8','0','1'):
            cells.append(r)
    verify(all(int(r['saved_conflict'])==0 for r in cells if not 492<=int(r['n'])<=516), 'heatmap crop')
    verify(len(data)==18000 and len(cells)==1040, 'slice dimensions')
    with (path/'heatmap.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=[*cells[0], 'in_article'],lineterminator='\n')
        w.writeheader()
        for r in cells:
            w.writerow(dict(**r,in_article=int(492<=int(r['n'])<=516)))
    phases = (0,1,8,16,112,496)
    flips = 0
    with (path/'phase-sensitivity.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['side','n','pad','order','tile','ways',*[f'saved_ph{ph}' for ph in phases],
                    'min_saved','max_saved','both_signs'])
        for k,group in sorted(data.items()):
            verify(set(group)==set(phases),k)
            x = [int(group[ph]['saved_conflict']) for ph in phases]
            flip = int(min(x)<0<max(x))
            flips += flip
            w.writerow([*k,*x,min(x),max(x),flip])
    verify(flips==3114,'sign reversal count')
    def load(n=512,p=16,t=0,w=8,s='B',o='row',ph=0):
        return data[s,n,p,o,t,w][ph]
    def x(*args,**kw):
        return int(load(*args,**kw)['saved_conflict'])
    def totals(*args,**kw):
        r=load(*args,**kw)
        return tuple(int(r[k]) for k in ('conflict0','conflictp','total0','totalp','saved_cold','saved_capacity'))
    verify(totals()==(46080,0,52224,6144,0,0),'primary')
    verify(totals(496)==(0,44640,5952,50592,0,0),'negative')
    verify(totals(p=2)==(46080,0,52224,6228,-12,-72),'small pad')
    verify(totals(p=2,t=16)[:2]==(1395,1797) and x(p=4,t=16)==1395,'tile switch')
    verify(x(p=2,s='A',o='col')==46080 and x(p=2,s='A')==x(p=2,o='col')==0,'mirror')
    verify(int(load(p=2,s='A')['saved_total'])==int(load(p=2,o='col')['saved_total'])==-12,'reverse')
    verify([x(p=1,t=16,ph=ph) for ph in phases]==[-1653,1236,1277,-1484,-1532,-1653],'alignment')
    for n in (128,256,512,1024):
        verify(x(n)==n*90 and x(n-16)==-(n-16)*90,('power',n))
    verify([x(p=1,w=w) for w in (1,16)]==[45498,7561],'ways')
    verify(totals(112,1,w=1)==(175,173,1519,1607,-6,-84),'conflicts vs total')
    broad = next(csvread(path/'broad-summary.csv'))
    for name,value in dict(pairs=108000,x_fewer=29596,x_equal=47191,x_more=31213,
                           fewer_x_more_m=4590,fewer_x_same_m=145).items():
        verify(int(broad[name])==value,name)
    gate=list(csvread(path/'native-gate.csv'))
    verify(len(gate)==128 and all(r['status']=='inconclusive' and not any(
        r[f's{i}_{stat}'] for i in (1,2) for stat in ('lo','hi','median_ratio')) for r in gate),
        'no unsupported timing claims')
    ctrls=[r for r in csvread(path/'session-audit.csv') if r['pad']=='0']
    verify(len(ctrls)==32 and all(r['status']=='control_failed' for r in ctrls),'sham')
    scaled = [[float(r['scaled_log_mad']) for r in ctrls if r['session']==s] for s in ('1','2')]
    verify([round(median(x),3) for x in scaled]==[.248,.322] and
           round(min(scaled[0]+scaled[1]),3)==.128,'control dispersion')
    verify(all(v>.05 for row in scaled for v in row),'all control dispersions')
    print('Article audit passed. 1,040 heatmap cells, 18,000 phase groups, 3,114 sign reversals.')
    print('Numerical examples, the 32 control checks and 128 withheld comparisons verified.')


if __name__=='__main__':
    build(Path(sys.argv[1]))
