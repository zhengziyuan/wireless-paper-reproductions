"""Upper bounds on feasible improvements around the saved phase vectors.

The same slot and target-power constraints are required throughout.
Rivals stay at fixed admissible directions for an upper bound, even when
the location of the true maximum changes arbitrarily along a phase move.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from peak_check import (ROOT,DB,ETA,FLOOR,DIRECTIONS,require,parse,array,matrix)
from peak_report import encode,read,tabulate

RADII=(.001,.005,.01,.025,.05,.10,.15,.20)
LENGTH=np.sqrt(656.)
ROUND_GUARD=1.e-9


def contributing(q):
    phi=parse(q['phi']);theta=parse(q['theta'])
    real=np.arange(400).reshape(20,20)
    ids=[]
    for k in q['point']['slots']:
        r,c=divmod(k,5)
        ids.append(real[r:r+16,c:c+16].ravel())
    ids=np.array(ids)
    W=np.array([array(phi,theta,k).ravel()for k in q['point']['slots']])
    test=q['test'];a=test['active']
    need_floor=test['floor']
    nu=np.array(need_floor['multipliers'])
    base=np.array(need_floor['minimum'])
    weights=np.array([r['weight']for r in a])
    require(np.all(weights>0.)and np.all(nu>=0.)and abs(weights.sum()-1.)<1.e-9,'positive dual')
    weights/=weights.sum()
    target=np.array([r['target']for r in a])
    who=np.r_[np.arange(9),target]
    coords=np.vstack((DIRECTIONS,np.array([r['angles']for r in a])))
    field=matrix(coords)*W[who]
    signal_weight=nu+np.bincount(target,weights,minlength=9)
    return field,who,ids,signal_weight,weights,nu,base


def terms(A,who,ids,a,w,b,base,second=False):
    voltage=A.sum(axis=1)
    power=ETA*abs(voltage)**4
    frac=power[9:]/(power[9:]+FLOOR)
    score=float(a@np.log(power[:9])-b@np.log(base)-w@np.log(power[9:]+FLOOR))
    R=A/voltage[:,None]
    Y=np.column_stack((R,np.take_along_axis(R,ids[who],axis=1)))
    G=-4.*Y.imag
    coef=np.r_[a,-w*frac]
    g=coef@G
    if not second:return score,g
    # Hessian at fixed rival directions, including the cross-layer terms.
    H=4.*np.real(Y.T@(coef[:,None]*Y))
    H-=G[9:].T@((w*frac*(1.-frac))[:,None]*G[9:])
    j=np.arange(400);k=np.arange(400,656)
    for t,index in enumerate(ids):
        loc=who==t
        block=4.*(coef[loc]@R[loc].real)
        H[j,j]-=block
        H[k,k]-=block[index]
        H[index,k]-=block[index]
        H[k,index]-=block[index]
    return score,g,.5*(H+H.T),abs(voltage)


def verify_gradient(data,g,H,v):
    A,who,ids,*rest=data
    rng=np.random.default_rng(721)
    err=0.
    for u in (v,np.r_[np.ones(400),np.zeros(256)],np.r_[np.zeros(400),rng.normal(size=256)],
              rng.normal(size=656)):
        u=u/np.linalg.norm(u)
        phases=np.broadcast_to(u[:400],(9,400)).copy()
        phases[np.arange(9)[:,None],ids]+=u[400:]
        eps=2.e-5
        x,y=[terms(A*np.exp(1j*phases[who]*(s*eps)),who,ids,*rest)for s in (-1,1)]
        error_g=abs((y[0]-x[0])/(2.*eps)-g@u)
        error_h=np.linalg.norm((y[1]-x[1])/(2.*eps)-H@u)
        err=max(err,float(error_g),float(error_h))
    require(err<1.e-6,'fixed-angle gradient and curvature')
    return err


def coefficients(v,a,w,radius):
    """Second- and third-order derivative bounds per unit phase norm."""
    den=v-LENGTH*radius-ROUND_GUARD
    require(min(den)>0.,'nonzero field on the entire ball')
    u=LENGTH/den
    first=4.*u
    second=4.*(2./den+u*u)
    third=4.*(2.*np.sqrt(2.)/den+6.*u/den+2.*u**3)
    # For an upper bound on minus the second derivative of a regularized
    # log power, its nonpositive variance term can be omitted.
    C2=float(a@second[:9]+w@second[9:])
    # For the third derivative use an absolute bound on the logistic terms.
    rho=np.minimum(.25,FLOOR/(ETA*den[9:]**4+FLOOR))
    correction=rho*(3.*first[9:]*second[9:]+first[9:]**3)
    C3=float(a@third[:9]+w@(third[9:]+correction))
    return C2,C3,float(den.min())


def bound(name,q,ref):
    data=contributing(q)
    f,g,H,v=terms(*data,second=True)
    norm=float(np.linalg.norm(g));slack=f-ref['lower_db']/DB
    proof=ref['certificate']
    require(abs(proof['gradient']-norm)<1.e-9 and abs(proof['slack']-slack)<1.e-9,
            'matching first-order data')
    values,V=np.linalg.eigh(H)
    peak=float(values[-1])
    err=verify_gradient(data,g,H,V[:,-1])
    shifted=max(0.,peak)+1.e-8
    B=shifted*np.eye(len(g))-H
    L=np.linalg.cholesky(B)
    error=float(np.linalg.norm(B-L@L.T,np.inf))
    require(error<1.e-8,'spectral upper bound')
    safe=shifted+error+ROUND_GUARD
    diagnostics=dict(weights=len(data[4]),gradient=norm,slack=float(slack),
            fixed_eigenvalue=peak,fixed_upper=safe,cholesky_error=error,derivative_error=err,
            weakest_voltage=float(v.min()),radius_units='joint Euclidean norm in radians')
    a,w=data[3:5]
    rows=[]
    for r in RADII:
        C2,C3,margin=coefficients(v,a,w,r)
        front=max(0.,slack)+norm*r+ROUND_GUARD
        elementary=front+.5*C2*r*r
        sharp=front+.5*safe*r*r+C3*r**3/6.
        value=DB*min(elementary,sharp)
        rows.append(dict(design=name,radius=r,rms_degrees=np.rad2deg(r/LENGTH),
            guaranteed_voltage=margin,first_order_db=DB*front,second_derivative=C2,
            third_derivative=C3,quadratic_bound_db=DB*elementary,cubic_bound_db=DB*sharp,
            maximum_gain_db=value,absolute_upper_db=ref['lower_db']+value))
    return diagnostics,rows


def build(folder=ROOT):
    checks=read(folder/'enclosures.json')
    with (folder/'summary.csv').open(encoding='utf8',newline='')as f:
        cases=[v['design']for v in csv.DictReader(f)if v['selected']=='1'and v['protected']=='1']
    require(len(cases)==2,'both initial schedules')
    details={};rows=[]
    for key in cases:
        ref=checks[key]
        diag,pairs=bound(key,read(ROOT/ref['filename']),ref)
        details[key]=diag
        rows+=pairs
    return {'stationarity.json':encode(details),'local-gain.csv':tabulate(rows)}


def verify(folder=ROOT):
    outputs=build(folder)
    diag=read(folder/'stationarity.json')
    for key,entry in json.loads(outputs['stationarity.json']).items():
        for label,value in entry.items():
            stored=diag[key][label]
            if isinstance(value,float):require(abs(value-stored)<2.e-7,label)
            else:require(value==stored,label)
    actual=csv.DictReader(outputs['local-gain.csv'].splitlines())
    previous=csv.DictReader((folder/'local-gain.csv').read_text(encoding='utf8').splitlines())
    pairs=0
    for x,y in zip(actual,previous,strict=True):
        require(set(x)==set(y) and x['design']==y['design'],'local envelope rows')
        for k in x:
            if k!='design':require(np.isclose(float(x[k]),float(y[k]),rtol=1.e-9,atol=1.e-8),k)
        pairs+=1
    return dict(rows=pairs,designs=len(diag),derivative_error=max(s['derivative_error']for s in diag.values()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=ROOT)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    if a.output:
        a.output.mkdir(parents=True,exist_ok=False)
        for file,body in build(a.input).items():(a.output/file).write_bytes(body.encode())
    else:print(verify(a.input))
