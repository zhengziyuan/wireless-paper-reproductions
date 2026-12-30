"""Run correlated and independent tests for one of three archived examples."""
from pathlib import Path
import argparse
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from model_curves import read,LANES,SCHEMES
from physics import generated,scenario
from rayleigh import series,moments
from coordinates import audit


def data_for(f,d,root=None):
    if root is None:root=HERE/f'pair{f}'
    q=read(root/f'example-{d}.json')
    assert q['base']==f and q['index']//100==d//5-1
    n=6 if f==16 else 8
    g=q['index']%100
    k=10**(d/10)
    dist,el,az,z,_=generated(n,5,g)
    job=dict(N=n,M=5,A=2.,power=1.,kappa=k,correlated=True,realization=g,figure=f,
             geometry=dict(distances_m=dist,elevation=el,azimuth=az),nlos_re=z.real,nlos_im=z.imag)
    return job,q,scenario(n,5,g,k)


def verify(model,sc,saved):
    stats={}
    for mode in SCHEMES:
        x=np.asarray(model[mode])
        controls=audit(x,sc,1.,mode,2.)
        assert controls['first_stop']and controls['sweeps']==len(x)-1
        assert controls['max_gap_ratio']<=1 and controls['max_primal_ratio']<=1
        assert controls['min_increment']>=-1.e-6 and controls['min_lower_slack']>=-1.e-6
        values,minimum=series(x,sc,mode)
        assert minimum>0
        stats[mode+'_iid']=values[:,0]
        stats[mode+'_corr']=values[:,1]
        if mode=='MRT':
            stats['MRT_moments']=moments(x,sc)
    peak={}
    for name,data in stats.items():
        ref=np.asarray(saved[name])
        assert ref.shape==data.shape
        delta=float(abs(data-ref).max())
        assert delta<1.e-8
        peak[name]=delta
    return peak


def native_exchange(job,case,file):
    from scipy.io import savemat
    native={key:np.asarray(case['models'][1][key])for key in SCHEMES}
    with file.open('xb')as fp:
        # Keep sizes as doubles, as with MATLAB jsondecode. Multiplying integer
        # scalars by floating-point arrays otherwise changes MATLAB arithmetic.
        wire={**job, 'N':float(job['N']), 'M':float(job['M'])}
        savemat(fp,dict(job=wire,paths=native,expected=case['rates'][1]),oned_as='column')


def example(f,d,file=None):
    job,q,sc=data_for(f,d)
    print('Antenna count',job['N'],'geometry',job['realization'],'Rician factor',d,'dB')
    for j,lang in enumerate(LANES):
        print(lang,verify(q['models'][j],sc,q['rates'][j]))
    if file is not None:
        native_exchange(job,q,file)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('figure',type=int,choices=[14,16])
    ap.add_argument('db',type=int,choices=[5,10,15])
    ap.add_argument('--mat',type=Path)
    args=ap.parse_args()
    example(args.figure,args.db,args.mat)
