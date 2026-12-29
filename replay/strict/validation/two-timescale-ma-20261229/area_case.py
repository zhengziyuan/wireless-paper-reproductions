"""Check one geometry against independent physical calculations."""
import argparse
import json
import numpy as np
from area import anchor, check_case, directory, need, read, setting, verify_fixed, METHODS, RELEASED
from physics import scenario, channel, mobile, fixed_suite


def replay(f, ordinal):
    meta=setting(f,ordinal)
    block=ordinal-ordinal%50
    row=read(directory(f)/f'area-{block:04d}.json')[ordinal%50]
    k,j=anchor(f,ordinal)
    baseline=read(directory(k)/f'fixed-{j-j%50:04d}.json')[j%50]
    verify_fixed((k,j),baseline)
    stats,means,positions_gap=check_case(f,ordinal,row,baseline)
    sc=scenario(meta['N'],meta['M'],meta['realization'],meta['kappa'])
    rates,checks=fixed_suite(sc,meta['power'])
    need(sum(v['unconverged'] for v in checks.values())==baseline['summary']['caps'],'fixed QT cap')
    for q in checks.values():
        need(q['max_power_excess']<=1e-6 and q['max_decrease']<=1e-6 and q['max_complementarity']<=1e-6,'fixed constraints')
    vectors=[]
    for pair in row[6]:
        uv=[]
        for mode,x in zip(['MRT','ZF'],pair,strict=True):
            r,p,e=mobile(channel(x,sc),meta['power'],mode)
            need(max(abs(p-meta['power']))<1e-8,'power equality')
            if mode=='ZF':
                need(max(e)<1e-8,'leakage')
            uv.append(r)
        vectors.append(uv+[rates[m] for m in METHODS[2:]])
    vectors=np.asarray(vectors)
    need(vectors.shape==(2,5,1000) and np.isfinite(vectors).all(),'sample sizes')
    estimated=vectors.mean(axis=2)
    mean_error=abs(estimated-means)
    need(mean_error.max()<1e-8,'sample mean')
    observed=abs(vectors[0,:2]-vectors[1,:2]).max(axis=1)
    need(abs(observed-row[4][:2]).max()<2e-8,'receiver difference')
    return dict(case=meta,methods=list(METHODS),movement_sweeps=stats['sweeps'],fixed_steps=checks,
                max_coordinate_difference=positions_gap,mean_error=mean_error.tolist(),
                mobile_draw_gaps=observed.tolist(),means=estimated.tolist(),reuse_tags=row[2])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('figure',type=int,choices=RELEASED)
    p.add_argument('ordinal',type=int)
    a=p.parse_args()
    print(json.dumps(replay(a.figure,a.ordinal),indent=2))
