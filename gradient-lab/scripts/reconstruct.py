"""Separate end-to-end NumPy reconstruction from seeds through each spectral measurement.

The Rust masks, code images and CSV rows are comparison targets, never generative inputs.
This check uses a real half-spectrum FFT with explicit Hermitian multiplicities. verify.py
also recomputes the full complex FFT, taper and saved block values for the example frames.
"""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from math import pi, cos, sin
import sys
import numpy as np
from verify import index_csv, decode, encode, frame
from summarize import load, groups, average, save

N = 512
S = 64
ALL = (1 << 64) - 1
OFFSETS = [(0,0),(1,0),(0,1),(1,1),(7,11),(31,23),(16,32),(63,61)]
SCENES = {'shadow':(9.5,6.5), 'midtone':(51.5,18.5), 'steep':(127.5,128.5)}
METRICS = ['bias','code_bias','mse','fixed16','fixed32','high']


def scramble(x):
    x = (x + 0x9e3779b97f4a7c15) & ALL
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9 & ALL
    x = (x ^ (x >> 27)) * 0x94d049bb133111eb & ALL
    return x ^ (x >> 31)


def unit(x):
    return ((scramble(x) >> 32) + .5) / 2**32


def white(key, x, y):
    words = ((y.astype(np.uint64) << 32) + x.astype(np.uint64)) ^ np.uint64(key)
    return unit(words)


def mask(index):
    # Rebuild independently using full periodic rolls and zero-mask recomputation.
    key = scramble(0x4d41534b5f363421 ^ index)
    sorted_indices = sorted(range(S*S), key=lambda i:scramble(i ^ key))
    d = np.minimum(np.arange(S), S-np.arange(S))
    kernel = np.rint(1e12 * np.exp(-np.add.outer(d*d,d*d)/4.5)).astype(np.int64)
    bitmap = np.zeros((S,S), dtype=bool)
    density = np.zeros((S,S), dtype=np.int64)
    ranks = np.full((S,S), -1, dtype=int)
    def flip(i):
        bitmap.flat[i] = not bitmap.flat[i]
        shift = np.roll(kernel, divmod(int(i),S), axis=(0,1))
        if bitmap.flat[i]:
            density[:] += shift
        else:
            density[:] -= shift
    def crowded():
        return np.where(bitmap, density, -1).argmax()
    def empty():
        return np.where(bitmap, 10**16, density).argmin()
    for i in sorted_indices[:410]:
        flip(i)
    for step in range(100000):
        i = crowded()
        flip(i)
        j = empty()
        if density.flat[i] <= density.flat[j]:
            flip(i)
            break
        flip(j)
    else:
        raise AssertionError('nonconvergent mask')
    initial = bitmap.copy()
    for k in range(409, -1, -1):
        i = crowded()
        ranks.flat[i] = k
        flip(i)
    assert not density.any()
    for i in initial.ravel().nonzero()[0]:
        flip(i)
    for k in range(410, S*S//2):
        i = empty()
        ranks.flat[i] = k
        flip(i)
    remaining = ~bitmap.copy()
    bitmap.fill(False)
    density.fill(0)
    for i in remaining.ravel().nonzero()[0]:
        flip(i)
    for k in range(S*S//2, S*S):
        i = crowded()
        ranks.flat[i] = k
        flip(i)
    np.testing.assert_array_equal(np.sort(ranks.ravel()), np.arange(S*S))
    return ranks


def regenerate_masks(root):
    ranks = [mask(i) for i in range(4)]
    for i, a in enumerate(ranks):
        np.testing.assert_array_equal(a, np.loadtxt(root/f'mask{i}.csv', delimiter=','))
    print('All 16,384 void-and-cluster ranks agree exactly.',flush=True)
    return [(a+.5)/a.size for a in ranks]


def bayer():
    b = np.array([[0]])
    for _ in range(3):
        b = np.block([[4*b,4*b+2],[4*b+3,4*b+1]])
    return (b+.5)/64


def schedule(phase):
    for j in range(16):
        if phase == 'holdout':
            yield 'holdout','curved',j,0,0,0
            continue
        for scene in SCENES:
            if phase == 'main':
                for angle in [0,15,30,45,90]:
                    yield 'main',scene,j,angle,0,0
            elif phase == 'sensitivity' and scene != 'steep':
                for group in ('crop','phase'):
                    for x,y in OFFSETS[1:]:
                        yield group,scene,j,15,x,y


def reference(scene, key, angle, x, y):
    u,v = (x+.5)/N-.5, (y+.5)/N-.5
    shift = unit(key)-.5
    if scene != 'curved':
        a,span = SCENES[scene]
        r = angle*pi/180
        return a+shift+span*(u*cos(r)+v*sin(r))
    r = np.sqrt((u+.17)**2+(v-.09)**2+.0025)
    light = 34.5+shift+25*r+.24*np.sin(2*pi*(5*u+44*u**2+7*v))
    for j in range(6):
        r,f,p = [unit(key^(0x7465787400000000+3*j+k)) for k in range(3)]
        phase = (12+74*f)*(u*cos(2*pi*r)+v*sin(2*pi*r))+p
        light += .085*np.cos(2*pi*phase)
    return light


def reduce2(a):
    return (a[::2,::2]+a[1::2,::2]+a[::2,1::2]+a[1::2,1::2]) / 4


def quant(z, t):
    down = np.floor(z)
    return down+(z-down >= t)


@lru_cache(None)
def grid(n):
    x = np.arange(n//2+1)
    y = np.minimum(np.arange(n),n-np.arange(n))
    r = np.add.outer(y*y,x*x)
    w = np.full(x.size, 2.)
    w[0]=w[-1]=1
    return r,w


def measure(err, code):
    n = len(err)
    r,w = grid(n)
    p = (np.abs(np.fft.rfft2(err))/err.size)**2
    p[0,0]=0
    q = p*w
    return dict(bias=err.mean(), mse=(err**2).mean(),
                code_bias=code.mean(),code_mse=(code**2).mean(),
                low=q[r <= (n//16)**2].sum(),
                mid=q[(r > (n//16)**2) & (r <= (n//4)**2)].sum(),
                high=q[r > (n//4)**2].sum(), peak=p.max()/q.sum(),
                fixed16=q[r <= 16**2].sum(),fixed32=q[r <= 32**2].sum())


def verify(root, phase, masks):
    path = root / phase
    table = index_csv(path/'metrics.csv','id','stage')
    archive = index_csv(path/'frames'/'manifest.csv','id')
    follow = {} if phase=='sensitivity' else index_csv(path/'followup.csv','case','pipe','start','finish')
    base_count,follow_count = len(table),len(follow)
    y,x = np.ogrid[:N,:N]
    b = bayer()
    worst = defaultdict(float)
    def compare(expected,row):
        for metric,v in expected.items():
            if metric in row:
                delta = abs(v-float(row[metric]))
                if not delta < 5e-11:
                    raise AssertionError((tag,metric,v,row[metric],delta))
                worst[metric]=max(worst[metric],delta)
    for number,(group,scene,j,angle,dx,dy) in enumerate(schedule(phase)):
        if number%80==0:
            print('Reconstructing',phase,number+1,flush=True)
        tag = f'{group}_{scene}_s{j:02}_a{angle:02}_x{dx}_y{dy}'
        key = scramble(j ^ (0x686f6c646f757421 if scene=='curved' else 0x6772616469656e74))
        wk = scramble(key ^ 0x77686974655f6b79)
        light = reference(scene,key,angle,x+(dx if group=='crop' else 0),y+(dy if group=='crop' else 0))
        ref_box = reduce2(light)
        thresholds={'nearest':.5, 'white':white(wk,x+dx,y+dy),
                    'bayer':b[(y+dy)%8,(x+dx)%8],
                    'blue':masks[j%4][(y+dy)%64,(x+dx)%64]}
        fresh = {'half_up':.5, 'even':None,
                 'fresh_white':white(scramble(wk^0x66726573685f3278),x[:,:256],y[:256]),
                 'fresh_blue':masks[(j+1)%4][y[:256]%64,x[:,:256]%64]}
        for pipe in ('linear','srgb'):
            target, small = encode(light,pipe), encode(ref_box,pipe)
            encoded_boxes = {'defer':small}
            for method,t in thresholds.items():
                sid = tag+'_'+pipe+'_'+method
                q = quant(target,t)
                if (sid,) in archive:
                    sample=archive.pop((sid,))
                    np.testing.assert_array_equal(q,frame(path/sample['code_file'],'u1',512))
                    np.testing.assert_allclose(light,frame(path/sample['ref_file'],'<f8',512),atol=2e-12,rtol=0)
                full = decode(q,pipe)
                box_light = reduce2(full)
                z = encode(box_light,pipe)
                last = np.floor(z+.5)
                encoded_boxes[method] = z
                for stage,error,cerr in [('native',full-light,q-target),
                                         ('box',box_light-ref_box,z-small),
                                         ('recode',decode(last,pipe)-ref_box,last-small)]:
                    row = table.pop((sid,stage))
                    assert row['white_key']==f'{wk:016x}' and int(row['mask'])==j%4
                    compare(measure(error,cerr),row)
            if phase!='sensitivity' and scene!='steep':
                for start in ('white','blue','defer'):
                    a = encoded_boxes[start]
                    for finish,t in fresh.items():
                        last = np.rint(a) if t is None else quant(a,t)
                        row = follow.pop((tag,pipe,start,finish))
                        compare(measure(decode(last,pipe)-ref_box,last-small),row)
    assert not table and not follow and not archive
    print(f'{phase} PASS. From seeds: {base_count} stage rows and {follow_count} exploratory rows.')
    print('Maximum absolute differences:', ' '.join(f'{k}={v:.3g}' for k,v in sorted(worst.items())))


def summarize_diagnostic(root):
    data=[]
    for p in ['main','holdout']:
        original=index_csv(root/p/'metrics.csv','id','stage')
        for r in load(root/p/'followup.csv'):
            for k in METRICS:
                r[k]=float(r[k])
            if r['finish']=='half_up' and r['start']!='defer':
                ref=original[r['case']+'_'+r['pipe']+'_'+r['start'],'recode']
                for k in METRICS:
                    assert r[k]==float(ref['low' if k=='fixed16' else k])
            data.append(r)
    keys=('scene','pipe','start','finish')
    total=[{**dict(zip(keys,ks)),'frames':len(g),**average(g,METRICS)}
           for ks,g in groups(data,*keys).items()]
    assert len(total)==72 and len(data)==4224
    save(root/'summary'/'followup_means.csv',total)
    print('All repeated half-up endpoints match the main code exactly.')


if __name__=='__main__':
    root=Path(sys.argv[1])
    masks=regenerate_masks(root)
    for part in ('main','sensitivity','holdout'):
        verify(root,part,masks)
    summarize_diagnostic(root)
