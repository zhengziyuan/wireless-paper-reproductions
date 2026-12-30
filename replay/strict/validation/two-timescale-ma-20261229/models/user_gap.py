"""Independent sample-by-sample checks for terminal discrepancies in Figure 17."""
import numpy as np
from hashlib import sha256


def control(n,g,k,mode,py,mt,config):
    from estimate import inputs,design_scene,received
    from physics import scenario,channel,mobile,fixed_positions
    from coordinates import audit
    from block_moves import run_group
    from core import optimize,instantaneous
    from run import scenario as scalar_scene
    from figures import make_job
    poses=inputs(n,[(g,k)])
    sc=design_scene(poses[0])
    spec=dict(N=n,M=n-1,kappa=100.,power=1.,A=2.,figure=17,point=k/50,
              error_type='user_error_m',error_amplitude=k/50)
    job=make_job(spec,config,g)
    if poses[0]!=job['estimated_geometry']:raise ValueError('geometry')
    s,x0=scalar_scene(config,n,n-1,100.,1.,2.,poses[0])
    truth,_=scalar_scene(config,n,n-1,100.,1.,2.,job['geometry'])
    true=scenario(n,n-1,g,100.)
    if not np.array_equal(fixed_positions(n),x0):raise ValueError('input position')
    z=np.asarray(job['nlos_re'])+1j*np.asarray(job['nlos_im'])
    v,h=optimize(x0,s,mode)
    t=run_group([sc],n,mode,vertices=True)[0]
    records=[]
    for states,saved in ((h['positions'],h),(t['positions'],None)):
        path=np.array(states)
        diag=audit(path,sc,1.,mode,saved=saved)
        if not (diag['first_stop'] and max(diag['max_gap_ratio'],diag['max_primal_ratio'])<=1.):
            raise ValueError('independent audit')
        records.append([diag['sweeps'],diag['last_increase'],sha256(path.astype('<f8').tobytes()).hexdigest()])
    final=np.stack((np.array(py['terminal']),np.array(mt['terminal']),v,t['positions'][-1]))
    samples=[];e=0.
    for x in final:
        original=instantaneous(x,truth,z,mode)['sample_sum_rates']
        q,_,_=received(n,g,x,mode)
        r,p,l=mobile(channel(x,true),1.,mode)
        e=max(e,float(abs(r-original).max()),float(abs(r-q).max()))
        if e>=1.e-8 or abs(p-1).max()>=1.e-8 or (mode=='ZF' and l.max()>=1.e-9):
            raise ValueError('receiver')
        samples.append(r)
    for row,trial in zip((py,mt),samples[:2],strict=True):
        if abs(row['mean']-trial.mean())>=1e-8:raise ValueError('observed mean')
    rates=np.stack(samples)
    delta=abs(rates[0]-rates[1])
    ids=np.flatnonzero(delta>1.e-6)
    return dict(N=n,g=g,level=k,mode=mode,order=['python','matlab','scalar','single_batch'],
                maximum_same_position=e,between=float(delta.max()),count=len(ids),indices=ids.tolist(),
                means=rates.mean(axis=1).tolist(),positions=final.tolist(),maximum_at=int(delta.argmax()),
                rates_at_maximum=rates[:,delta.argmax()].tolist(),
                maximum_position=np.max(abs(final[:,None]-final[None,:]),axis=(2,3)).tolist(),
                maximum_sample=np.max(abs(rates[:,None]-rates[None,:]),axis=2).tolist(),fresh_stops=records,
                batch_path_identical_to_archive=records[1][2]==py['path_sha256'],
                recorded_stops=[[x['sweeps'],x['last_increase']]for x in (py,mt)])



if __name__=='__main__':
    from pathlib import Path
    import sys,json
    here=Path(__file__).resolve().parent
    src=here.parents[4]/'strict'/'two-timescale-ma'
    sys.path[:0]=[str(here.parent),str(src)]
    from users import cases,unpack
    cfg=json.loads((src/'configs/full-ao10000-fig03-18-v2.json').read_bytes())
    for n in (4,6):
        for row in cases(n):
            for j,mode in enumerate(('MRT','ZF')):
                if row[5][j]<=1e-6:continue
                g,a=divmod(row[0],50)
                z=control(n,g,a+1,mode,unpack(row[1+j],n),unpack(row[3+j],n),cfg)
                print(n,g,a+1,mode,z['count'],z['between'],z['maximum_same_position'])

