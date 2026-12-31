"""Read numerical variables from a saved instantaneous hotspot experiment.

This adapter works with historical MATLAB v5 files. It never runs an input script.
Only numerical arrays are transferred to the independent MATLAB checker.
"""
from pathlib import Path
from io import BytesIO
import hashlib
import json
import math
import argparse
import numpy as np
from scipy.io import loadmat, whosmat, savemat
from scipy.special import jv

VARS=('H_StG H_init H_LOS H_rayleigh H_rician G_beam r_rician r_LOS r_rayleigh phi W K U M N J P_T '
      'Upsilon k_r cas_PL capacity_record iterations rand_size B_u G_R lambda_c T_cs D k_b pos_array '
      'pos_user pos_RIS pos_unit bore_sight k capacity_record_NoRIS capacity_record_RandomRIS '
      'channel_realizaitons iteration_time max_Capa_real').split()
FIELDS=['capacity_record','capacity_record_NoRIS','capacity_record_RandomRIS']


def need(ok,msg):
    if not ok:raise ValueError(msg)


def peak(x):
    return float(np.max(np.abs(x)))


def read_packet(b):
    meta={name:kind for name,shape,kind in whosmat(BytesIO(b))}
    names=[k for k in VARS if k in meta and meta[k] in ('double','single','logical','uint8','uint16','uint32',
                                                        'uint64','int8','int16','int32','int64')]
    z=loadmat(BytesIO(b),variable_names=names)
    q={k:z[k].astype(complex if np.iscomplexobj(z[k])else float)for k in names}
    need(q['capacity_record'].ndim==2 and q['capacity_record'].size>0,'missing history')
    need((q['M'].item(),q['N'].item(),q['J'].item()) in [(25,16,16),(20,16,16)],'model size')
    need(q['K'].item()+q['U'].item()==16 and 1<=q['U'].item()<=6,'population')
    return q


def channel_factor(channel,los,nlos):
    # k is also a loop index in the archived scripts. Recover the two
    # amplitudes independently of any rate or reference reading.
    basis=np.stack([los.ravel(),nlos.ravel()],axis=1)
    a,_,rank,_=np.linalg.lstsq(basis,channel.ravel(),rcond=None)
    need(rank==2 and np.isfinite(a).all() and min(a.real)>0,'independent fading components')
    value=(a[0].real/a[1].real)**2
    rounded=round(float(value),10)
    rebuild=np.sqrt(rounded/(1.+rounded))*los+nlos/np.sqrt(1.+rounded)
    return rounded,peak(channel-rebuild)


def geometry(q):
    g=q['pos_array']
    users=q['pos_user']
    elements=q['pos_unit']
    k=int(q['K'].item())
    a=np.concatenate([users,elements])
    delta=a[:,None,:]-g[None,:,:]
    dist=np.linalg.norm(delta,axis=2)
    lam=q['lambda_c'].item()
    phase=-2j*np.pi/lam
    sat=np.exp(phase*dist)
    ground=np.exp(phase*np.linalg.norm(users[k:,None,:]-elements[None,:,:],axis=2))
    # Reversing the direction on the satellite-to-panel segment does not change sin(theta).
    theta=np.arccos(np.clip((delta@q['bore_sight'].ravel())/dist,-1.,1.))
    x=(np.pi*q['D'].item()/lam)*np.sin(theta)
    factor=q['G_R'].item()/(q['k_b'].item()*q['B_u'].item()*q['T_cs'].item())
    need(np.min(x)>0,'nonzero beam angle')
    gain=(jv(1,x)/(2*x)+36*jv(3,x)/(x**3))*np.sqrt(factor)*lam/(4*np.pi*dist)
    return [peak(sat-q['H_LOS']),peak(ground-q['r_LOS']),peak(gain-q['G_beam'])]


def score(q):
    k=int(q['K'].item())
    h=q['H_StG']
    new=h[:16].copy()
    new[k:]+=(q['r_rician']*q['phi'])@h[16:]*q['cas_PL'].item()
    diff=peak(new-q['H_init'])
    z=dict(channel_error=diff,phase_error=peak(np.abs(q['phi'])-1.))
    if 'W' not in q:
        z['status']='no_numeric_beam'
        return z
    w=q['W']
    if not np.isfinite(w).all():
        z['status']='nonfinite_beam'
        return z
    received=np.abs(new@w.T)**2
    signal=received.diagonal().copy()
    np.fill_diagonal(received,0.)
    ratio=signal/(1.+received.sum(axis=1))
    power=float(np.sum(abs(w)**2))
    rate=math.fsum(np.log2(1.+ratio[k:]))
    last=q['capacity_record'][-1,-1]
    gap=abs(float(rate-last)) if np.isfinite(last) else None
    safety=float(min(ratio[:k]-q['Upsilon'].ravel()[:k]))
    same=diff<1.e-7 and gap is not None and gap<1.e-7
    physical=(power<=q['P_T'].item()+1.e-5 and safety>=-1.e-5 and z['phase_error']<=1.e-7)
    z.update(power=power,margin=safety,rate=float(rate),gap=gap,physical=bool(physical),
             status='linked' if same else 'unlinked')
    return z


def identify(q):
    a,b=channel_factor(q['H_rician'],q['H_LOS'],q['H_rayleigh'].T)
    c,d=channel_factor(q['r_rician'],q['r_LOS'],q['r_rayleigh'])
    pars={k:float(q[k].item())if k in q else None for k in
          'K U M N J P_T k_r cas_PL iterations rand_size B_u G_R lambda_c T_cs D k_b k'.split()}
    k=int(pars['K'])
    pars.update(satellite=a,ground=c,protected=float(q['Upsilon'].ravel()[0]),
                initial=float(q['Upsilon'].ravel()[-1]))
    need(peak(q['Upsilon'].ravel()[:k]-pars['protected'])==0 and
         peak(q['Upsilon'].ravel()[k:]-pars['initial'])==0,'per-user targets')
    return dict(parameters=pars,geometry=geometry(q),satellite_error=b,ground_error=d,
                attenuation_error=peak(q['H_rician']*q['G_beam']-q['H_StG']),beam=score(q))


def series(q):
    for j,name in enumerate(FIELDS):
        if name in q and q[name].size:
            z=q[name]
            need(np.max(np.abs(z.imag))<1.e-8 if np.iscomplexobj(z) else True,'nonreal rate')
            yield ['AO','NoRIS','RandRIS'][j],z.real

def basic(q):
    output=identify(q)
    output['history']={k:dict(shape=list(v.shape),finite=int(np.isfinite(v).all(axis=1).sum()))
                       for k,v in series(q)}
    return output


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('saved',type=Path)
    arg.add_argument('--exchange',type=Path)
    args=arg.parse_args()
    x=read_packet(args.saved.read_bytes())
    print(json.dumps(basic(x),allow_nan=False,indent=2))
    if args.exchange:
        with args.exchange.open('xb')as f:savemat(f,{'case1':x},do_compression=True)
