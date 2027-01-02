"""Recompute a nine-target chirp, reciprocal response and schedule derivatives."""
from pathlib import Path
import json
import sys
import numpy as np
import phase_offset as o
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sensing import Echo, envelope, chirp, analytic_schedule
from aperture import need


def reciprocity():
    c=np.array([1.,1.j])
    v=np.ones(2,complex)
    psd=np.outer(c.conj(),c)
    symmetric=np.outer(c,c)
    a=np.vdot(v,psd@v)
    b=np.vdot(v,symmetric@v)
    need(a==2. and b==2.j,'Hermitian square')
    u=c.conj()
    same=abs((c@u)**2)**2
    mixed=abs((c@u)*np.vdot(c,u))**2
    need(same==16. and mixed==0.,'transpose on the way back')
    # A direct complex matrix calculation with normalized BS vectors.
    L=4
    p=.5
    beta=-.12+.51j
    feed=np.exp(.27j*np.arange(L))
    a0=np.exp(-.38j*np.arange(2))
    R=np.outer(a0,feed)
    D=np.diag(np.exp(.12j*np.arange(2)))
    send=np.sqrt(p/L)*feed.conj()
    receive=feed/np.sqrt(L)
    signal=np.vdot(receive,R.T@D@np.outer(c,c)@D@R@send)*beta
    scalar=np.sqrt(p)*L*beta*(c@D@a0)**2
    err=max(abs(np.vdot(send,send)-p),abs(np.vdot(receive,receive)-1.),abs(signal-scalar))
    need(err<2.e-13,'normalized return')
    return dict(psd_power=float(a.real**2),symmetric_square=float((b*b).real),
                reciprocal_power=float(same),mixed_power=float(mixed),matrix_error=float(err))


def derivatives(model,x):
    # Perturb all components a little to work on a smooth assignment branch.
    u=np.arange(1,len(x)+1,dtype=float)
    x=x+.013*np.sin(.713*u)
    value,slots=model.choose(x)
    f,J=model.gradient(x,slots)
    need(np.max(abs(value-f))<1.e-11,'log ratios')
    lam=np.arange(1.,model.k+1)
    lam/=lam.sum()
    rho=.27
    _,weight,level=envelope(f,lam,rho)
    resid=np.max(abs(np.maximum(lam+rho*(level-f),0.)-weight))
    need(resid<2.e-14 and abs(sum(weight)-1.)<2.e-14,'epigraph')
    step=1.e-5
    tests=[]
    for d in (np.cos(.23*u)*(u<=model.m),np.sin(.41*u)*(u>model.m),np.cos(.73*u)):
        d=d/np.linalg.norm(d)
        args=[model.choose(x+t*d)for t in (step,-step)]
        need(all(np.array_equal(a[1],slots)for a in args),'locally fixed positions')
        left,right=[a[0]for a in args]
        per_row=float(max(abs((left-right)/(2*step)-J@d)))
        one=float(-weight@(J@d))
        two=float((envelope(left,lam,rho)[0]-envelope(right,lam,rho)[0])/(2*step))
        need(max(abs(one-two),per_row)<1.e-7,'angle derivatives')
        tests.append(dict(analytic=one,finite_difference=two,max_row_error=per_row))
    return dict(positive_weights=int(sum(weight>0)),projection_error=float(resid),tests=tests)


def compute():
    case=dict(ms1=[20,20],ms2=[16,16],Kphi=3,Ktheta=3,power_dbm=30)
    first,second,idx=o.direct(case)
    U,V,formula=o.components(case)
    need(np.array_equal(idx,analytic_schedule(case))and np.array_equal(idx,formula),'stops')
    ref=U+V
    err=float(max(np.max(abs(first-U)),np.max(abs(second-V))))
    x=chirp(case)
    laws={}
    for tag,scale in o.LAWS.items():
        model=Echo(case,scale)
        full=model.response(*model.angles(x))
        err=max(err,float(np.max(abs(full-ref))))
        scores=model.metrics(x,idx)
        free=model.metrics(x)
        e=scale*abs(ref)**4
        for r in range(9):
            col=idx[r]
            i=sum(e[k,col]for k in range(9)if k!=r)
            db=10.*np.log10(e[r,col]/(1.+i))
            need(abs(db-scores['per_target'][r])<1.e-9,'interference')
        laws[tag]=dict(geometric=scores,scheduled=free,derivative=derivatives(model,x))
    need(err<1.e-9,'angular sums')
    results=o.solve(case,0)
    for item in results:
        o.Offset((first,second,idx),case,item['law'],item['choice']).check(item)
    _,_,_,stops,_=o.geometry(case)
    nonphysical=np.flatnonzero(np.linalg.norm(stops[idx],axis=1)>4.)
    return dict(reciprocity=reciprocity(),max_field_error=err,
                outside_disk=nonphysical.tolist(),laws=laws,offsets=results)


if __name__=='__main__':
    print(json.dumps(compute(),allow_nan=False,indent=2))
