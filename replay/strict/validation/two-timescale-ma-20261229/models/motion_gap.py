"""Separate geometry and receiver effects for all Figure 18 draw discrepancies."""
from pathlib import Path
import json,sys
import numpy as np
HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    sys.path[:0]=[str(HERE.parent),str(HERE.parents[4]/'strict/two-timescale-ma')]
from displacement import nominal,offsets,LEVELS,MODES,check
from physics import channel,mobile,scenario


def compare(bank,n,g,m,record,cfg):
    from estimate import received
    from figures import make_job
    from run import scenario as scalar_scene
    from core import instantaneous,optimize
    j=MODES.index(m)
    coords,base=nominal(bank,n,g)
    err=offsets(n,g)
    true=scenario(n,n-1,g,100.)
    controls=[]
    worst=0.
    for k,a in enumerate(LEVELS):
        case=dict(N=n,M=n-1,kappa=100.,power=1.,A=2.,figure=18,point=a,
                  error_type='antenna_error_lambda',error_amplitude=a)
        q=make_job(case,cfg,g)
        check(np.array_equal(err[k],q['antenna_position_error']),'mechanical offset')
        if not k:
            scene,x=scalar_scene(cfg,n,n-1,100.,1.,2.,q['geometry'])
            A,h=optimize(x,scene,m)
            Z=np.asarray(q['nlos_re'])+1j*np.asarray(q['nlos_im'])
            positions=np.stack([coords[0,j],coords[1,j],A])
            sweeps=len(h['positions'])-1
        R=[]
        for v in positions+err[k]:
            sr=instantaneous(v,scene,Z,m)['sample_sum_rates']
            rr=received(n,g,v,m)[0]
            qr=mobile(channel(v,true),1.,m)[0]
            worst=max(worst,float(abs(rr-qr).max()),float(abs(sr-qr).max()))
            R.append(qr)
        check(worst<1e-8,'receiver')
        R=np.array(R)
        check(max(abs(R[i].mean()-record['means'][k][i][j])for i in (0,1))<1e-8,'archived means')
        diff=abs(R[0]-R[1])
        idx=np.flatnonzero(diff>1e-6)
        p=int(diff.argmax())
        controls.append(dict(k=k,mean=R.mean(axis=1).tolist(),indices=idx.tolist(),peak=p,
                maximum=float(diff[p]),rates=R[:,p].tolist()))
    peak=max(controls,key=lambda u:u['maximum'])
    check(abs(peak['maximum']-record['cross'][j])<1e-8,'draw maximum')
    return dict(N=n,g=g,mode=m,order=['python','matlab','scalar'],positions=positions.tolist(),
         maximum_position=np.max(abs(positions[:,None]-positions[None,:]),axis=(2,3)).tolist(),
         scalar_sweeps=sweeps,count=sum(len(s['indices'])for s in controls),level=peak['k'],maximum=peak['maximum'],
         same_location=worst,levels=controls)


if __name__=='__main__':
    from stress import cases
    cfg=json.loads((HERE.parents[4]/'strict/two-timescale-ma/configs/full-ao10000-fig03-18-v2.json').read_bytes())
    for n in (4,6):
        for r in cases(n):
            for j,m in enumerate(MODES):
                if r['cross'][j]>1e-6:
                    out=compare(HERE.parent,n,r['g'],m,r,cfg)
                    print(n,r['g'],m,out['count'],out['level'],out['maximum'],out['same_location'])
