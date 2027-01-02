"""Directional derivative tests on all field components and array families."""
import numpy as np
from second_order import (local,retract,measures,need,encode,N)
from plan import layout


def first_order(x,state,active):
    w,p,r=state
    item=x.evaluate(w[None],p[None],r[None])
    g=encode(item['gw'][0])*np.sqrt(x.watts)
    s=item['angle'][0]if x.enabled else np.empty(0)
    return item['utility'][0],np.concatenate((g,s,item['rotation'][0,active]))


def compare(a,b):
    return float(np.linalg.norm(a-b)/max(1.,np.linalg.norm(a),np.linalg.norm(b)))


def sample(p,rng):
    x=p.active([11])
    v=rng.normal(size=(x.m,x.k+x.m,2))
    w=v[:,:,0]+1j*v[:,:,1]
    w*=np.sqrt(x.watts)/np.linalg.norm(w)
    phase=np.exp(1j*rng.uniform(-np.pi,np.pi,N))
    # Keep these finite-difference tests inside one smooth visibility cell.
    for _ in range(400):
        r=x.limits*rng.uniform(-.9,.9,6)
        z=x.channels(r[None])
        if any(np.min(abs(q[2]))<2.e-4 for q in z[3][2:]if q is not None):continue
        if x.metrics(w[None],x.field(z,phase[None]))['overlap'][0]>1.e-10:
            return x,(w,phase,r)
    raise RuntimeError('no differentiable test case')


def check():
    rng=np.random.default_rng(2026123106)
    points=layout()[0]
    seen=set()
    test=[]
    for i,p in enumerate(points[:390]):
        key=(p.shape,p.b,p.bs>0,p.ris is None,bool(p.ris),p.k)
        if key in seen and p.rho!=1000.:continue
        seen.add(key)
        x,state=sample(p,rng)
        for freeze in (False,True)if p.bs or p.ris else (False,):
            item=local(x,0,*state,freeze)
            active=item['free']
            n=item['dimension']
            g=item['g']
            initial,actual=first_order(x,state,active)
            u=encode(state[0])/np.sqrt(x.watts)
            def tangent(v):
                z=v.copy()
                z[:n]-=(u@z[:n])*u
                return z
            row=[i,freeze,compare(initial,item['value']),compare(g,actual)]
            for _ in range(2):
                d=rng.normal(size=len(g))
                d/=np.linalg.norm(d)
                step=5.e-6
                def difference(v,project):
                    samples=[]
                    for s in (-1.,1.):
                        q=retract(x,*state,(step*s)*v,active,unit=project,box=False)
                        f,a=first_order(x,q,active)
                        if project:
                            b=encode(q[0])/np.sqrt(x.watts)
                            a[:n]-=b*(a[:n]@b)
                        samples.append((f,a))
                    a,b=samples
                    return (b[0]-a[0])/(2.*step),(b[1]-a[1])/(2.*step)
                slope,curvature=difference(d,False)
                v=tangent(d)
                _,H=difference(v,True)
                # The first derivative projection depends on w itself.
                # Restrict the result of its directional derivative as well.
                row.extend((compare(slope,g@d),compare(curvature,item['h']@d),
                            compare(tangent(H),item['H']@v)))
            test.append(row)
    array=np.array(test)
    out=dict(shapes=len(seen),points=len(test),directions=len(test)*2,
         value=float(max(array[:,2])),gradient=float(max(array[:,3])),
         slope=float(np.max(array[:,4::3])),hessian=float(np.max(array[:,5::3])),
         tangent=float(np.max(array[:,6::3])))
    return out,test


if __name__=='__main__':
    answer,errors=check()
    print(answer)
    need(max(answer['value'],answer['gradient'])<1.e-8,'physical values or derivatives')
    need(max(answer['slope'],answer['hessian'],answer['tangent'])<1.e-5,'directional derivatives')
