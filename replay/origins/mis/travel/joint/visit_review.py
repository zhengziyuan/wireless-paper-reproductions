"""Independent numerical validation. No route optimizer or phase solver.

Use explicit rectangular windows, direct fields and two dense recursions.
All internal tolerances here are on the normalized power used by the
phase solver. Convert to the linear SNR only for exported comparisons.
"""
import json
from pathlib import Path
import math
import numpy as np

HOME=Path(__file__).resolve().parent
MAXLEN=10000000
GUARD=2.e-10


def need(ok,msg):
    if not ok:
        raise ValueError(msg)


def read(p):
    return json.loads(p.read_bytes())


def inputs():
    return [z for t in ('map','splits','users') for p in sorted(
            (HOME.parent/'cases').glob(t+'-*.json')) for z in read(p)]


def geometry(item):
    nr,nc=item['m']
    hr,hc=item['n']
    k=item['K']
    ii,jj=np.indices((nr,nc)).reshape(2,-1)
    angles=np.linspace(-math.pi/3.,math.pi/3.,k)
    em=np.exp(1j*math.pi/math.sqrt(2.)*(np.outer(np.sin(angles),ii)+
                                      np.outer(np.cos(angles),jj)))
    shifts=np.array([(i,j) for i in range(nr-hr+1) for j in range(nc-hc+1)])
    allpos=np.arange(nr*nc).reshape(nr,nc)
    cells=np.stack([allpos[i:i+hr,j:j+hc].ravel() for i,j in shifts])
    dist=np.abs(shifts[:,None,:]-shifts[None,:,:]).sum(axis=2)
    return em,cells,dist


def reach(ok,dist):
    # Prefix lengths include travel from home and all covered users.
    p=[]
    val=dist[0]
    for y in ok:
        val=np.where(y,val,MAXLEN)
        p.append(val)
        val=np.min(val[:,None]+dist,axis=0)
    return np.array(p)


def verify_prices(price,k):
    w=np.asarray(price)
    need(w.shape==(k,) and np.isfinite(w).all() and w.min()>=0.
         and abs(w.sum()-1.)<1.e-9,'user simplex')
    return w/w.sum()


def inspect(item,result):
    code=item['code']
    A,idx,D=geometry(item)
    k,m=A.shape
    n=idx.shape[1]
    scale=k/m**2
    factor=.01/scale
    trip=2*int(max(D[0]))
    need(result['code']==code and item['trip']==result['trip']==trip and
         len(result['levels'])==3 and abs(result['scale']-factor)<1.e-10,'metadata '+code)
    details=[]
    previous=item['first']
    for j,t in enumerate(result['levels']):
        budget=trip*(1<<j)
        need(t['times']==(1<<j) and t['budget']==budget,'movement budget')
        s=t['branch']
        p=np.asarray(s['schedule'])
        need(p.shape==(k,) and p.dtype.kind in 'iu' and min(p)>=0 and max(p)<len(D),
             'integer schedule')
        route=np.r_[0,p,0]
        steps=int(D[route[1:],route[:-1]].sum())
        need(steps==t['moves']<=budget,'travel')
        x=np.array(t['x'],float)
        need(x.shape==(m+n,) and np.isfinite(x).all(),'two sets of finite angles')
        phase=np.exp(1j*x)
        sheets=np.tile(phase[:m],(len(D),1))
        sheets[np.arange(len(D))[:,None],idx]*=phase[m:]
        field=A@sheets.T
        table=scale*abs(field)**2
        scores=table[np.arange(k),p]
        v=float(min(scores))
        need(abs(v-t['value'])<1.e-9 and max(item['values'][j+1],previous) <= v*factor+1.e-6,
             'attained and monotone')
        previous=v*factor
        # Exclude a better fixed-phase route at the declared optimum.
        upper=reach(table>t['exact']+1.e-9,D)[-1]+D[0]
        lower=reach(table>=t['exact']-1.e-9,D)[-1]+D[0]
        need(upper.min()>budget and lower.min()<=budget,'bottleneck bracketing')
        # Gradient by an explicit incidence matrix, without the gather used in training.
        J=np.zeros((k,m+n))
        for i,stop in enumerate(p):
            incident=A[i]*sheets[stop]
            d=2.*scale*np.real(1j*incident*np.conj(field[i,stop]))
            J[i,:m]=d
            J[i,m:]=d[idx[stop]]
        w=verify_prices(s['multipliers'],k)
        gradient=float(np.linalg.norm(w@J))
        gap=float(w@(scores-v))
        need(abs(gradient-s['gradient'])<1.e-9 and abs(gap-s['slack'])<1.e-9,
             'fixed-route equilibrium')
        valid=gradient<=1.e-5 and gap<=1.e-6
        need(valid==s['passed'],'fixed-route classification')
        # Build the support at every stop using dense travel, both directions.
        q=t['local']
        r=q['radius']
        need(r==1.e-4,'angle ball radius')
        curvature=2.*k/m*r*r
        box=table+2*r*scale*abs(field)*math.sqrt(m+n)+curvature
        mask=box+GUARD>=v
        ok=reach(mask,D)+reach(mask[::-1],D)[::-1]<=budget
        fixed=ok.sum(1)==1
        need(int(ok.sum())==q['viable'] and int(fixed.sum())==q['forced']
             and ok[np.arange(k),p].all(),'forced user stops')
        price=np.asarray(q['weights'])
        cap=float(np.min(np.where(ok,box,-np.inf).max(1)))-v+GUARD
        if price.sum()>0.:
            price=verify_prices(price,k)
            need(not np.any(price[~fixed]),'every weighted stop forced')
            cap=min(cap,float(price@(scores-v)+r*np.linalg.norm(price@J)+curvature+GUARD))
        else:
            need(price.shape==(k,) and (price==0.).all(),'null weights')
        need(abs(cap-q['upper'])<1.e-9 and (cap<=1.e-6)==q['passed'],'local enclosure')
        passed=valid and q['passed'] and t['exact']-t['value']<=1.e-8
        need(passed==(t['status']=='verified'),'reporting')
        details.append(dict(score=previous,normalized=v,moves=steps,budget=budget,gradient=gradient,
                         gap=gap,change=cap,passed=passed,minimum=float(scores.min())))
    return details
