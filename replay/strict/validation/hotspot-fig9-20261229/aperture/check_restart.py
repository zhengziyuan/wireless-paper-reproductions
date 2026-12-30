"""A first-iteration native stall, with identical inputs for a separate solver."""
import json,struct
from pathlib import Path
import numpy as np
if __package__:
    from .beam_equations import solve,need
elif (Path(__file__).parent/'beam_equations.py').is_file():
    from beam_equations import solve,need
else:
    from active import solve,need

def array(q,shape):
    def part(k):
        return np.array([struct.unpack('>d',bytes.fromhex(z))[0] for z in q[k]]).reshape(shape,order='F')
    return part('re')+1j*part('im')

def check(r):
    need((r['index'],r['size'])==(137,20000),'draw and size')
    H=array(r['H'],(6,16))
    G=array(r['G'],(10,16))
    W=array(r['prev'],(16,16))
    a=array(r['a'],(6,))
    target=np.full(10,10**.3)
    Y=np.vstack((H,G))@W
    diag=np.diag(Y).copy()
    np.fill_diagonal(Y,0)
    den=1+(abs(Y)**2).sum(axis=1)
    need(max(abs(diag[:6]/den[:6]-a))<1.e-12,'auxiliaries')
    need(max(abs(abs(diag[6:])**2/den[6:]-target))<1.e-10,'protected initialization')
    need(np.linalg.norm(W)**2<100,'initial power')
    bad=r['halt']
    need(bad['step']==9 and max(abs(np.array(bad['residual'])))>100 and
         0<bad['rcond']<1.e-18,'preserve failed iteration')
    # Rebuild its residual from the archived log parameters, independently of the solver.
    z=np.exp(bad['point'])
    U=np.vstack([H,G])
    c=np.r_[z[:6]*abs(a)**2,z[6:16]]
    A=z[16]*np.eye(16)+U.conj().T@(c[:,None]*U)
    L=np.linalg.solve(A,U.conj().T)
    h=np.diag(U@L).real
    sig=np.r_[z[:6]*a/(1/h[:6]-c[:6]),np.sqrt(z[17:])]
    P=L*(sig/h)
    T=U@P
    np.fill_diagonal(T,0)
    den=1+(abs(T)**2).sum(axis=1)
    t=1+2*(a.conj()*sig[:6]).real-abs(a)**2*den[:6]
    res=np.r_[z[:6]*t-1,np.log(c[6:]*h[6:]*(1+1/target)),
              np.log(np.linalg.norm(P)**2/100),np.log(z[17:]/(target*den[6:]))]
    err=float(np.max(abs(res-np.array(bad['residual']))))
    need(err<1.e-8,'failed iterate')
    p,proof,_=solve(H,G,W,1.,100.,target,a)
    gap,primal,qt,stationarity,slack,objective,true_rate,step,retry=r['accepted']
    need(0<=gap<=1.e-7 and 0<=primal<1.e-8 and qt<1.e-8 and
         stationarity>=0 and slack>=-1.e-8 and 0<=step<60 and retry==1,'native update')
    delta=abs(objective-proof['objective'])
    change=abs(true_rate-proof['true_rate'])
    need(max(delta,change)<1.e-7,'two fixed-input evaluations')
    return dict(failed_residual_error=err,python_objective=proof['objective'],
                python_gap=proof['absolute'],python_primal=proof['primal'],
                objective_difference=float(delta),true_rate_difference=float(change))

if __name__=='__main__':
    q=json.loads(Path(__file__).with_name('restart.json').read_text('utf8'))
    result=check(q)
    for k,v in q['control'].items():
        need(abs(result[k]-v)<1.e-8,k)
    print(result)
