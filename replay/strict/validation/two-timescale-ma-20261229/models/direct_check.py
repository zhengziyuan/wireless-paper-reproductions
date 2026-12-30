"""Compare selected complete paths with the original unbatched optimizer."""
from pathlib import Path
import json
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
SRC=HERE.parents[4]/'strict'/'two-timescale-ma'
if __name__=='__main__':
    sys.path[:0]=[str(HERE.parent),str(SRC)]

def compare(n,g,levels,config):
    from estimate import inputs, design_scene, received
    from block_moves import run_group
    from core import optimize,instantaneous
    from run import scenario
    from figures import make_job
    from coordinates import audit
    from physics import fixed_positions
    poses=inputs(n,[(g,j)for j in levels])
    scenes=[design_scene(d)for d in poses]
    out=[]
    for m in ('MRT','ZF'):
        mobile=run_group(scenes,n,m)
        for i,k in enumerate(levels):
            spec=dict(N=n,M=n-1,kappa=100.,power=1.,A=2.,figure=17,point=k/50,
                      error_type='user_error_m',error_amplitude=k/50)
            job=make_job(spec,config,g)
            assert poses[i]==job['estimated_geometry']
            design,t=scenario(config,n,n-1,100.,1.,2.,poses[i])
            true,_=scenario(config,n,n-1,100.,1.,2.,job['geometry'])
            assert np.array_equal(t,fixed_positions(n))
            z=np.asarray(job['nlos_re'])+1j*np.asarray(job['nlos_im'])
            pos,hist=optimize(t,design,m)
            rates=instantaneous(pos,true,z,m)
            own=received(n,g,pos,m)[0]
            test=mobile[i]
            x=test['positions']
            diff=float(abs(x[-1]-pos).max())
            check=audit(hist['positions'],scenes[i],1.,m,saved=hist)
            test_check=audit(x,scenes[i],1.,m)
            for d in (check,test_check):
                assert d['first_stop'] and d['max_primal_ratio']<=1 and d['max_gap_ratio']<=1
                assert d['max_objective_error']<1e-8 and not d['saved_certificate_violations']
                assert d['min_lower_slack']>=-1e-6 and d['min_increment']>=-1e-6
            assert test['converged'] and hist['converged']
            out.append(dict(N=n,g=g,level=k,mode=m,scalar=check['sweeps'],batch=test_check['sweeps'],
                same_state_max=float(abs(own-rates['sample_sum_rates']).max()),terminal_difference=diff,
                maximum_coordinate_difference=float(abs(x-hist['positions']).max()) if len(x)==len(hist['positions']) else None,
                maximum_objective_difference=float(abs(test['objective']-hist['objective']).max()) if len(x)==len(hist['positions']) else None,
                scalar_mean=float(own.mean()),batch_mean=float(received(n,g,x[-1],m)[0].mean())))
    return out

if __name__=='__main__':
    config=json.loads((SRC/'configs/full-ao10000-fig03-18-v2.json').read_bytes())
    for n in (4,6):
        for row in compare(n,0,(25,),config):
            print(json.dumps(row))
