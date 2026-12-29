"""Re-create adjacent independent N=8 designs with the published budgets."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from one_geometry import make
from coordinates import audit
from physics import scenario,channel,mobile
from array_design import design


def experiment(f,slot,geometries,scalar):
    if not (f==12 and slot==11 or f==14 and slot in (0,1,2)):
        raise ValueError('Figure 12 slot 11 or Figure 14 slots 0, 1, 2')
    if not geometries or len(set(geometries))!=len(geometries):
        raise ValueError('distinct geometries required')
    jobs=[]
    for g in geometries:
        job,cfg=make(f,slot,g)
        jobs.append(job)
    trial=design(jobs,cfg)
    out=[]
    for job,pair in zip(jobs,trial,strict=True):
        sc=scenario(job['N'],job['M'],job['realization'],job['kappa'])
        for m in ('MRT','ZF'):
            case=pair[m]
            x=np.asarray(case['positions'])
            z=audit(x,sc,1.,m)
            assert case['converged'] and z['first_stop']
            assert z['gap_exceedances']==z['primal_exceedances']==0
            assert z['min_lower_slack']>=-1e-6 and z['min_increment']>=-1e-6
            rates,p,l=mobile(channel(x[-1],sc),1.,m)
            assert abs(rates-case['samples']).max()<1e-8 and abs(p-1).max()<1e-8
            assert m!='ZF' or l.max()<1e-9
            entry=dict(figure=f,geometry=job['realization'],mode=m,sweeps=z['sweeps'],
                       maximum_gap_ratio=z['max_gap_ratio'],mean=case['mean'])
            if scalar:
                from core import optimize
                from run import scenario as settings
                c,t=settings(cfg,8,job['M'],job['kappa'],1.,2.,job['geometry'])
                pos,h=optimize(t,c,m)
                ctrl=audit(h['positions'],sc,1.,m,saved=h)
                assert ctrl['first_stop'] and not ctrl['saved_certificate_violations']
                r,_,_=mobile(channel(pos,sc),1.,m)
                entry.update(scalar_sweeps=ctrl['sweeps'],sample_gap=float(abs(r-rates).max()),
                    path_gap=float(abs(x-h['positions']).max()) if len(x)==len(h['positions']) else None)
            out.append(entry)
    return out


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('figure',type=int,choices=(12,14))
    ap.add_argument('slot',type=int)
    ap.add_argument('geometry',nargs='+',type=int)
    ap.add_argument('--scalar',action='store_true')
    a=ap.parse_args()
    print(json.dumps(experiment(a.figure,a.slot,a.geometry,a.scalar),indent=2))
