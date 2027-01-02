"""Case 13 pitch sensitivity, retaining the original 15 ground coordinates.

Only the separation of the satellite phase centres varies. This is a
separate array design experiment, not the nominal panel. No curve or
candidate phase is an input to the grid or to the selection rule.
"""
import json
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from shared_model import (P,HIGH,config,model,fields,need,adj,protect,bracket,audit)

PITCHES=tuple(range(100,1001,25))
NOMINAL=200
DIAMETER=500


def geometry(mm):
    """Physical spacing in millimetres. Altitude and aperture law stay fixed."""
    cfg=config(20,1)
    p=cfg['params']
    need(p['lambda_c']==.025 and p['D']==.5 and p['P_T']==P==100 and p['protected']==HIGH
         and p['satellite']==100 and p['ground']==1. and cfg['M']==25,'case 13 constants')
    x=cfg['locations']
    g=np.array(x['pos_array'])
    mesh=np.stack(np.meshgrid(*([[-1.5,-.5,.5,1.5]]*2),indexing='ij'),axis=-1).reshape(16,2)
    need(np.max(abs(g[:,:2]-mesh*.2))<1.e-15 and np.all(g[:,2]==550000.),'nominal grid')
    need(np.array_equal(x['pos_user'][-1],[8000.,0.,-5.]),'hotspot')
    if mm!=NOMINAL:
        g[:,:2]=mesh*(mm/1000.)
        x['pos_array']=g.tolist()
    return cfg


def protected(mm):
    z=model(geometry(mm))
    C=fields(z,np.ones(25))[:15]
    H=z['nhu_mean']
    power=np.abs(H)**2
    need(np.max(abs(power-100*z['nhu_variance']))<1.e-9,'unchanged line-of-sight ratio')
    u=H/np.linalg.norm(H,axis=1)[:,None]
    pair=(abs(u@adj(u))**2)[np.triu_indices(15,1)]
    return C,dict(average_overlap=float(pair.mean()),maximum_overlap=float(max(pair)),
                  weakest=float((1.01*power.sum(1)).min()),strongest=float((1.01*power.sum(1)).max()))


def solve(mm):
    need(mm in PITCHES,'fixed grid')
    C,row=protected(mm)
    witness=bracket(C,P,tight=True)
    primal,dual=audit(C,witness)
    need(witness['lower']>HIGH or witness['upper']<HIGH,'separate threshold')
    ok=witness['lower']>HIGH
    if ok:
        fit=protect(C,HIGH,P)
        need(fit['feasible'] and 0<fit['required']<P,'minimum power')
        demand=fit['required']
    else:
        demand=None
    return dict(mm=mm,witness=witness,required=demand,**row)


def summarize(items):
    need([v['mm']for v in items]==list(PITCHES),'all pitches')
    rows=[]
    for a in items:
        mm,w=a['mm'],a['witness']
        C,pair=protected(mm)
        need(max(abs(a[t]-v)for t,v in pair.items())<1.e-9,'actual geometry')
        need(w['watts']==P and 0<w['width']<1.e-7 and
             abs(w['width']-(w['upper']-w['lower']))<1.e-11,'linear bracket')
        audit(C,w)
        ok=w['lower']>HIGH
        need(ok or w['upper']<HIGH,'admission')
        need(ok==(a['required']is not None),'power availability')
        if ok:
            q=protect(C,HIGH,P)
            need(q['feasible'] and abs(a['required']-q['required'])<1.e-7,'power figure')
        rows.append(dict(mm=mm,wavelengths=mm//25,side_mm=mm*3,
                 lower=w['lower'],upper=w['upper'],lower_db=10.*np.log10(w['lower']),
                 upper_db=10.*np.log10(w['upper']),admit=int(ok),protected_watts=a['required'],
                 **pair))
    return rows


def designs(rows):
    """Predeclare the effective diameter and a three-sample neighborhood rule.

    Certification here is for the explicitly sampled spacings only. Neither
    a guarantee at all intermediate pitches nor mechanical calibration is
    implied. Filter on protected users before inspecting the hotspot rate.
    """
    need([v['mm']for v in rows]==list(PITCHES),'grid')
    candidates=[]
    for j in range(1,len(rows)-1):
        x=rows[j]
        if x['mm']<DIAMETER:continue
        score=min(t['lower']for t in rows[j-1:j+2])
        candidates.append((score,-x['mm']))
    best,key=max(candidates)
    targets=[DIAMETER,-key] if best>HIGH else [DIAMETER]
    return [t['mm']for t in rows if t['admit']and t['mm']in targets]


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    if a.output:
        a.output.mkdir(parents=True)
        rr=[]
        for mm in PITCHES:
            r=solve(mm)
            (a.output/f'bound-{mm:04d}.json').write_text(json.dumps(r,allow_nan=False),encoding='utf8')
            rr.append(r)
    else:
        rr=[json.loads((HERE/f'bound-{mm:04d}.json').read_bytes())for mm in PITCHES]
    rows=summarize(rr)
    for q in rows:
        print(q['mm'],q['lower_db'],q['admit'],q['protected_watts'])
    print('Eligible design examples [mm]',designs(rows))
