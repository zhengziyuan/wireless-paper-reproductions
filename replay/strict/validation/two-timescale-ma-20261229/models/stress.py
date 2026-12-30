"""Position error on the actual mechanical array, Figure 18."""
import json
from pathlib import Path
import sys
import math
import numpy as np
BASE = Path(__file__).resolve().parent
if __name__ == '__main__':
    sys.path.insert(0,str(BASE.parent))
from displacement import LEVELS, MODES, check, nominal, offsets, mechanical, evaluate
from extract_reference import rates

LANGUAGES = ('python','matlab')


def population(bank,n,rows):
    check(len(rows)==100 and n in (4,6), 'array size')
    X=np.asarray([e['means'] for e in rows])
    check(X.shape==(100,51,2,2) and np.isfinite(X).all() and X.min()>0,'rates')
    dist=[];box=[]
    for g,e in enumerate(rows):
        check(g==e['g'] and len(e['input_sha256'])==64,'order')
        check(e['margin']<1e-12 and e['mean_error']<1e-10 and e['zero']<1e-8,'paired identities')
        check(e['power']<1e-8 and e['leak']<1e-9 and max(e['same'])<1e-8,'power or same-state rate')
        check(np.all(np.max(abs(X[g,:,1]-X[g,:,0]),axis=0)<=np.asarray(e['cross'])+1e-10),'mean gap')
        coords,base=nominal(bank,n,g)
        check(abs(base-X[g,0]).max()<1e-8, 'missing nominal identity')
        _,spacing,room=mechanical(coords,offsets(n,g))
        dist.append(spacing)
        box.append(room)
    return X,np.stack(dist),np.stack(box)


def describe(bank,n,rows,reference):
    means,space,room=population(bank,n,rows)
    out={}
    for lane,lang in enumerate(LANGUAGES):
        curves={}
        for j,mode in enumerate(MODES):
            y=means[:,:,lane,j]
            a=space[:,:,lane,j]
            b=room[:,:,lane,j]
            check(a[:,0].min()>=-1e-6 and b[:,0].min()>=-1e-6,'starting constraint')
            mu=y.mean(axis=0)
            y0=y-y[:,0:1]
            source=np.asarray(reference[f'{mode}_N{n}'])
            gap=mu-source
            peak=int(abs(gap).argmax())
            curves[mode]=dict(mean=mu.tolist(),se=(y.std(axis=0,ddof=1)/10).tolist(),
                change_from_zero=y0.mean(axis=0).tolist(),paired_se=(y0.std(axis=0,ddof=1)/10).tolist(),
                below_spacing=(a < -1e-6).sum(axis=0).tolist(),outside_box=(b < -1e-6).sum(axis=0).tolist(),
                either=((a < -1e-6)|(b < -1e-6)).sum(axis=0).tolist(),
                minimum_spacing=(.5+a.min(axis=0)).tolist(),minimum_box_margin=b.min(axis=0).tolist(),
                reference=source.tolist(),signed=gap.tolist(),peak=peak,largest_difference=float(abs(gap[peak])))
        out[lang]=curves
    return dict(N=n,M=n-1,coordinates=5100,draws_per_language=10200000,curves=out,
             largest_power_error=max(u['power'] for u in rows),largest_zf_leakage=max(u['leak'] for u in rows),
             same_position_rate_error=max(max(u['same']) for u in rows),
             paired_draw_gap=max(max(u['cross']) for u in rows),
             paired_mean_gap=float(abs(means[:,:,0]-means[:,:,1]).max()))


def summarize(bank,groups,reference):
    ref=rates(reference,18)
    return dict(figure=18,levels=list(LEVELS),earlier_indices=list(range(0,51,5)),paper_pass=False,
                arrays=[describe(bank,n,groups[n],ref) for n in (4,6)])


def match(data, saved):
    """Allow last-place changes in distance and statistical reductions."""
    if type(data) is list:
        check(type(saved) is list and len(data)==len(saved), 'list length')
        for x,y in zip(data,saved):
            match(x,y)
    elif type(data) is dict:
        check(type(saved) is dict and data.keys()==saved.keys(), 'saved fields')
        for k,v in data.items():
            match(v,saved[k])
    elif type(data) is float:
        check(type(saved) is float and math.isfinite(data)
              and math.isclose(data,saved,abs_tol=1e-12,rel_tol=1e-12), 'numeric value')
    else:
        check(type(data) is type(saved) and data==saved, 'exact field')


def cases(n):
    return [r for i in range(0,100,25) for r in json.loads((BASE/f'jitter-{n}-{i:02d}.json').read_bytes())]


def replay(n,g,levels):
    record=cases(n)[g]
    coords,_=nominal(BASE.parent,n,g)
    rates_,power,leak,_,_=evaluate(n,g,coords,offsets(n,g),levels)
    err=abs(rates_.mean(axis=-1)-np.asarray(record['means'])[list(levels)]).max()
    check(err<1e-8 and power<1e-8 and leak<1e-9,'selected physical checks')
    return float(err)


if __name__ == '__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--all-draws', action='store_true')
    args=ap.parse_args()
    data=summarize(BASE.parent,{n:cases(n)for n in (4,6)},json.loads((BASE/'vectors.json').read_bytes()))
    saved=json.loads((BASE/'stress.json').read_bytes())
    match(data,saved)
    if args.all_draws:
        for n in (4,6):
            print(n,max(replay(n,g,range(51))for g in range(100)))
    print('Verified 51 amplitudes on both arrays')
