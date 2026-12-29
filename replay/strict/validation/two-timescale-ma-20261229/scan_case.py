"""Rebuild the full 1000 draws for one stored pair of terminal arrays."""
import argparse
import json
import math
import numpy as np

from physics import scenario, mobile, channel, fixed_suite
from regimes import COUNT, HISTORICAL, HERE, METHODS, condition, decode, check, verify_new


def replay(figure, ordinal):
    if not HISTORICAL[figure] <= ordinal < COUNT[figure]:
        raise ValueError(f'choose an ordinal in [{HISTORICAL[figure]}, {COUNT[figure]-1}] with archived coordinates')
    p=HERE/f'fig{figure:02d}'/f'block-{ordinal//50:02d}.json'
    saved=json.loads(p.read_text(encoding='utf8'))[ordinal%50]
    i, means, differences, _, diag, x=decode(saved)
    check(i==ordinal,'wrong case')
    n,m,_,k=condition(figure,i//100)
    verify_new(diag,x,n)
    sc=scenario(n,m,i%100,k)
    fixed, qt=fixed_suite(sc,1.)
    check(sum(v['unconverged'] for v in qt.values())==diag['fixed_cap'],'QT caps')
    check(max(v['max_power_excess'] for v in qt.values()) < 1e-6,'beam power')
    check(max(v['max_decrease'] for v in qt.values()) < 1e-6,'monotonicity')
    rows=[]
    for lane in x:
        out=[]
        for mode,pos in zip(('MRT','ZF'),lane,strict=True):
            r,power,leak=mobile(channel(pos,sc),1.,mode)
            check(max(abs(power-1)) < 1e-8, 'mobile transmit power')
            if mode=='ZF':
                check(max(leak)<1e-8, 'mobile cross-user leakage')
            out.append(r)
        rows.append(out+[fixed[k] for k in METHODS[2:]])
    rates=np.array(rows)
    check(rates.shape==(2,5,1000) and np.isfinite(rates).all(), 'rates')
    avg=np.array([[math.fsum(v)/1000 for v in lane] for lane in rates])
    error=abs(avg-means).max(axis=0)
    check(max(error)<=1e-8, 'reconstructed and archived rate')
    # Only the two mobile modes have individual saved terminal arrays.
    observed=np.max(abs(rates[0,:2]-rates[1,:2]), axis=1)
    check(max(abs(observed-differences[:2]))<=1e-8, 'paired mobile discrepancy')
    return dict(figure=figure, ordinal=ordinal, methods=list(METHODS), means=avg.tolist(),
                absolute_errors=error.tolist(), paired_mobile_maxima=observed.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('figure',type=int,choices=COUNT)
    p.add_argument('ordinal',type=int)
    a=p.parse_args()
    print(json.dumps(replay(a.figure,a.ordinal),indent=2))
