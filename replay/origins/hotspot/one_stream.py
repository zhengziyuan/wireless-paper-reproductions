"""A separate optimization diagnostic for historical diagonal control and missing AO curves.

At unit noise and fixed phase, solve the active variables for each possible
single scheduled terminal. Use the envelope derivative for the phase step.
The historical score is evaluated only after a design has been selected.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from single_beam import physical,result,need,adj


def phase_gradient(x,j,p,V):
    h,g,r,b,m,m0,c,mg=x
    Y=np.sqrt(m0*b/(1+b))*(adj(g)@V)
    B=np.sqrt(mg*c/(1+c))*r[:,j].conj()
    terms=(B*p)[:,None]*Y
    v=np.sqrt(m[j]*b/(1+b))*h[:,j].conj()@V+terms.sum(axis=0)
    diffuse=(m[j]+len(p)*m0*mg)/(1+b)*np.sum(abs(V)**2,axis=0)+mg/(1+c)*np.sum(abs(Y)**2,axis=0)
    power=abs(v)**2+diffuse
    a=1.+np.sum(power[:-1]);s=power[-1]
    slopes=-2*np.imag(terms*v.conj())
    g=(slopes[:,-1]-s/a*slopes[:,:-1].sum(axis=1))/((a+s)*np.log(2))
    return float(np.log2(1+s/a)),g


def solve(x,u,j,initial):
    def f(angles):
        p=np.exp(1j*angles)
        q,V=result(x,u,j,p,scaled=True)
        score,g=phase_gradient(x,j,p,V)
        need(abs(q['rate']-score)<1.e-8,'gradient score')
        return -score,-g
    z=minimize(f,initial,jac=True,method='L-BFGS-B',
          options=dict(maxiter=300,gtol=1.e-8,ftol=1.e-14,maxls=30))
    q,w=result(x,u,j,np.exp(1j*z.x),scaled=True)
    gap=float(np.linalg.norm(z.jac))
    q.update(steps=int(z.nit),gradient=gap,passed=gap<=1.e-5,status=int(z.status))
    return q,z.x


def evaluate(layout,db,n=3):
    x=physical(layout,db,reflected=.04)
    h,g,r,*_=x
    u=layout['U'];k=16-u
    out=[]
    for j in range(k,16):
        aligned=-np.angle(r[:,j].conj()*(adj(g)@h[:,j]))
        rng=np.random.default_rng([3309957,u,j])
        best=None
        for i in range(n):
            t=aligned if not i else 2*np.pi*rng.random(25)
            q,a=solve(x,u,j,t)
            q['start']=i
            if q['passed'] and (best is None or q['rate']>best['rate']):
                best=dict(q,angles=a.tolist())
            out.append(q)
        if j==k:winner=best
        elif best and (winner is None or best['rate']>winner['rate']):winner=best
    need(winner is not None,'no stopped return')
    return dict(db=db,U=u,results=out,winner=winner)


if __name__=='__main__':
    scenes=json.loads(Path(__file__).with_name('scenes.json').read_bytes())
    for db in (0,10,20):
        for scene in scenes:
            z=evaluate(scene,db)
            q=z['winner']
            print(db,scene['U'],q['served'],q['rate'],q['zero'],q['min_protected'])
