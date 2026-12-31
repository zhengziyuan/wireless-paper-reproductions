"""Fixed-pose consistency checks independent of the numerical optimizer.

The real span of planar element-difference harmonics relaxes all physical
covariance restrictions. Its least-squares projection gives a *lower*
bound on target error, not a prediction of achievable beam quality.
"""
from functools import lru_cache
from pathlib import Path
import csv
import json
import numpy as np
from channels import aim,inputs,need
from plan import layout
from records import tables
from link_control import KEYS

HERE=Path(__file__).resolve().parent


@lru_cache(maxsize=16)
def projection(shape,b):
    """Unconstrained coefficients on distinct in-plane element differences."""
    u,d=aim()
    z=u[:,2]
    visible=z>0.
    need(visible.sum()==33 and d[~visible].sum()==0.,'front target')
    mx,my=shape
    g=np.maximum(z,0.)**b
    g[~visible]=0.
    terms=[g]
    for x in range(mx):
        for y in range(-my+1,my):
            if x==0 and y<=0:
                continue
            phase=np.pi*(x*u[:,0]+y*u[:,1])
            terms.extend([g*np.cos(phase),g*np.sin(phase)])
    h=np.column_stack(terms)
    coeff,_,rank,s=np.linalg.lstsq(h,d,rcond=1.e-11)
    residue=d-h@coeff
    need(np.max(abs(h.T@residue))<=1.e-8,'projection orthogonality')
    floor=float(residue@residue/(d@d))
    need(0.<=floor<=1.,'floor domain')
    return dict(shape=list(shape),b=b,n=len(terms),rank=int(rank),
        relative_last=float(s[rank-1]/s[0]),front=floor,
        two_sided=(1.+floor)/2. if b==0 else floor)


def check(data=None):
    if data is None:
        data=tables()
    extra=tables(HERE/'gates')
    _,index=layout()
    points=layout()[0]
    eq=json.loads((HERE/'equal.json').read_bytes())[0]['records'][1]
    need(eq['source']=='gates','common 0-degree witness')
    ref=json.loads((HERE/'reference-v2.json').read_bytes())['figures']
    panel=csv.DictReader((HERE/'panels.csv').read_text('utf8').splitlines())
    bounds={}
    rows=[]
    for item in panel:
        i=int(item['id'])
        p=points[i]
        if item['quantity']!='nmse' or p.bs!=0 or p.ris is not None:
            continue
        group=item['axis']
        x=int(item['x'])
        seed=inputs(p.m,p.k,np.arange(1,101))
        # No eligible ray through the fixed BS and fixed RIS means only
        # the direct sensing matrix is left. On all other rays use zero
        # as the universal lower bound in the front-only model.
        open_ray=(seed['br'][:,:,2]>0.)&(seed['rb'][:,:,2]>0.)
        blocked=~open_ray.any(1)
        a=projection(p.shape,p.b)
        bounds[p.shape,p.b]=a
        tag=item['scheme']
        gate=eq['id'] if group=='range' else KEYS.index((group,x,tag))
        main=data[i]['nmse']
        taps=extra[gate]['nmse']
        need(np.min(main)>=a['front']-1.e-8 and
             np.all(taps[blocked]>=a['front']-1.e-8),'blocked direct support')
        alternate={'power0':'rear-power','array':'rear-array'}.get(group)
        if alternate:
            rear=data[index[alternate,x,tag]]['nmse']
            mixed=extra[KEYS.index((alternate,x,tag))]['nmse']
            full=data[index[alternate,x,'Fix+Fix']]['nmse']
            need(rear.min()>=a['two_sided']-1.e-8 and
                  min(mixed.min(),full.min())>=.5-1.e-8,'mirror support')
        else:
            rear=main
            mixed=taps
        old=float(item['paper'])
        err=.00002*float(np.ptp(ref[item['figure']]['ticks']))
        rows.append(dict(figure=int(item['figure']),x=x,id=i,b=p.b,reading=old,
            tolerance=err,bridge_blocked=int(blocked.sum()),direct=a['front'],
            user_off=float(blocked.mean())*a['front'],alternate_direct=a['two_sided'],
            alternate_user_off=.5 if alternate else float(blocked.mean())*a['front'],
            absent_mean=float(main.mean()),taps_off_mean=float(taps.mean()),
            alternate_absent_mean=float(rear.mean()),alternate_taps_off_mean=float(mixed.mean())))
    need(len(rows)==21 and len(bounds)==8,'fixed control axes')
    count={k:sum(z['reading']+z['tolerance']<z[k]for z in rows) for k in
           ('direct','user_off','alternate_direct','alternate_user_off')}
    return dict(total=len(rows),distinct=len({z['id']for z in rows}),
                below=count,bases=list(bounds.values()),cases=rows)


if __name__=='__main__':
    print(json.dumps(check(),allow_nan=False,indent=2))
