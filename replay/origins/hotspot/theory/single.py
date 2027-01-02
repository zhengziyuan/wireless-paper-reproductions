"""Re-optimize the downlink at every trial phase of a single hotspot."""
import numpy as np
from scipy.optimize import minimize
from envelope import (setup,solve,review,P,protect,array,Active,fields,adj,need,pack,CASES)


def polish(item):
    z,tau,C,D,A=setup(item['case'],True)
    n=len(C)
    t=tau+2.e-9
    budget=P-1.e-7
    admit=protect(C,t,budget)
    calls=[]
    def objective(a):
        x=np.r_[1.,np.exp(1j*a)]
        f=fields(z,x[1:].conj())
        v=Active(f,n,t,budget,admit).solve(np.ones(1),grad=False)
        W=v['W']
        gamma=float(v['ratios'][-1])
        U=W[:,:-1]@adj(W[:,:-1])
        den=1.+np.trace(U@f[-1]).real
        R=np.outer(W[:,-1],W[:,-1].conj())-gamma*U
        # Envelope derivative of log2(1 + desired/(noise + interference)).
        d=2.*np.imag(x.conj()*(A@(R@(adj(A)@x))))
        d=d[1:]/(np.log(2.)*(1.+gamma)*den)
        calls.append((v['rate'],a.copy(),W,np.linalg.norm(d),v['gap'],float(v['prices'][-1])))
        return -v['rate'],-d
    start=-np.angle(array(item['phase']))
    value,grad=objective(start)
    d=np.cos(np.arange(len(start))*.37)
    d=d/np.linalg.norm(d)
    h=1.e-4
    diff=(objective(start+d*h)[0]-objective(start-d*h)[0])/(2*h)
    fdev=abs(diff-d@grad)
    need(fdev<2.e-6,'phase derivative')
    calls=calls[:1]
    result=minimize(objective,start,jac=True,method='BFGS',options=dict(maxiter=130,gtol=1.e-10))
    best=max(calls,key=lambda v:v[0])
    sol=dict(item,phase=pack(np.exp(-1j*best[1])),lower_W=pack(best[2]))
    check=review(sol)
    need(abs(best[0]-check['lower'])<1.e-9 and best[0]>=-value-1.e-10,'polished downlink')
    summary=dict(start=float(-value),stop=float(best[0]),calls=len(calls),
                 iterations=result.nit,gradient=float(best[3]),initial=float(np.linalg.norm(grad)),
                 min_eigengap=float(min(v[4]for v in calls)),budget=best[5],
                 directional=float(-d@grad),central=float(-diff),error=float(fdev),
                 exit=int(result.status))
    return sol,summary
