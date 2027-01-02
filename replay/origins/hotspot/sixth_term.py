"""Test the objective/gradient index mismatch in the six-user AO copies.

The snapshot follows one active step. Only sixth_history.py uses the mixed
expression, in the explicitly marked sensitivity study.
"""
from pathlib import Path
import json
import numpy as np
from paired_ao import need,physical,initialization,initial_angles,moment,Surrogate,Passive,point

ROOT=Path(__file__).resolve().parent


def mixed(model,a):
    """Replace just the sixth denominator's reflected quadratic by the fourth."""
    phi=model.taps*np.exp(1j*a)[None,:]
    r=phi@model.Y
    z=r+model.d
    den=abs(z)**2+model.diffuse
    quad=abs(r)**2
    den[model.rows,model.ids]=0.
    quad[model.rows,model.ids]=0.
    d=den.sum(axis=1)+1.
    q=quad.sum(axis=1)
    e=d[5]+q[3]-q[5]
    def slope(i,terms):
        y=terms[i].copy()
        y[model.ids[i]]=0.
        return -2.*np.imag(phi[i]*(model.Y@y.conj()))
    f,g=model.fg(a)
    if e<=0.:
        return dict(den=float(d[5]),wrong=float(e),value=None)
    err=np.log2(e/d[5])
    h=slope(5,z)
    other=(h+slope(3,r)-slope(5,r))/e-h/d[5]
    return dict(den=float(d[5]),wrong=float(e),value=float(f+err),
           difference=float(err),delta=other/np.log(2.),gradient=g)


def inspect(model,a,v):
    q=mixed(model,a)
    if q['value']is None:return q
    delta=q.pop('delta')
    g=q.pop('gradient')
    eps=2.e-5
    lo,hi=[mixed(model,a+t*v)['value']for t in (-eps,eps)]
    need(lo is not None and hi is not None,'differentiable domain')
    finite=(hi-lo)/(2.*eps)
    error=abs(finite-(g+delta)@v)
    need(error<2.e-7,'derivative of the mixed expression')
    f1,f2=[model.fg(a+t*v)[0]for t in (-eps,eps)]
    test=abs((f2-f1)/(2.*eps)-g@v)
    need(test<2.e-7,'consistent derivative')
    return dict(**q,norm=float(np.linalg.norm(delta)),as_written=float(abs(finite-g@v)),
                corrected=float(test),check=float(error))


def experiment(scene):
    rows=[]
    for db in (0,10,20):
        physics=physical(scene,db,reflected=.04)
        init=initialization(physics,6)
        for i in range(50):
            a,x=initial_angles(db,6,i,1)
            cov=moment(physics,6,a)
            W,_,_=Surrogate(physics,cov,init).step(None)
            passive=Passive(physics,W,6,True)
            correct=Passive(physics,W,6,False)
            rng=np.random.default_rng([941,i,db])
            for start,v in [('incoming',a),('proposed_start',x[0])]:
                d=rng.normal(size=len(v));d/=np.linalg.norm(d)
                rec=inspect(passive,v,d)
                same=abs(correct.fg(v)[0]+point(physics,W,6,v)[1])
                need(same<1.e-8,'all taps match the physical moment')
                rows.append(dict(db=db,seed=i,location=start,consistent=same,**rec))
    kept=[r for r in rows if r['value']is not None]
    def summary(key):
        v=np.abs([r[key]for r in kept])
        return dict(median=float(np.median(v)),peak=float(max(v)),large=int(sum(v>1.e-6)))
    return dict(rows=rows,undefined=len(rows)-len(kept),tests={k:summary(k)for k in
         ('as_written','norm','difference','corrected','check','consistent')})


if __name__=='__main__':
    samples=json.loads((ROOT/'scenes.json').read_bytes())
    r=experiment(samples[5])
    print(len(r['rows']),r['undefined'],r['tests'])
