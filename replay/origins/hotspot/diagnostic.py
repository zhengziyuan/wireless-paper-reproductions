"""Verify the additional single-stream numerical experiment, including missing-AO settings."""
from one_stream import physical,result,phase_gradient,need,np
from single_beam import covariance
from scipy.linalg import eigvalsh
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def independent(x,k,j,p,ratio):
    """Check the optimized ratio with k independent Hermitian matrix pencils."""
    h,_,_,beta,mu,*_=x
    R=covariance(x,j,p)
    c=np.linalg.eigvalsh(R)[-1]
    weight=c*np.eye(16)+ratio*R
    cost=ratio
    for ell in range(k):
        a=h[:,ell]
        Q=(1+beta/.5)*np.outer(a,a.conj())-3*np.eye(16)
        lam=eigvalsh(Q,weight)[-1]
        need(lam>0,'positive mode')
        cost+=(50*beta+(1+beta)/mu[ell])/lam
    return abs(cost/(25*c)-1)


def check():
    scenes=json.loads((HERE/'scenes.json').read_bytes())
    data=json.loads((HERE/'envelope.json').read_bytes())
    n=0
    differences=[]
    trials=data['trial']
    need([(t['db'],t['U'])for t in trials]==[(db,u)for db in (0,10,20)for u in range(1,7)],'grid order')
    for item in trials:
        u=item['U'];k=16-u
        x=physical(scenes[u-1],item['db'],reflected=.04)
        z=item['winner'];j=k+z['served']-1
        r=item['results']
        need([(v['served'],v['start'])for v in r]==[(a,b)for a in range(1,u+1)for b in range(3)],'all starts')
        for v in r:
            need(v['passed']==(v['gradient']<=1.e-5) and v['steps']<=300 and
                 v['constraint']<1.e-8 and v['relative_root']<1.e-10,'termination and constraints')
            n+=int(v['passed'])
        w=max((v for v in r if v['passed']),key=lambda a:a['rate'])
        need(all(z[b]==w[b]for b in w),'selection by SINR rate')
        p=np.exp(1j*np.array(z['angles']))
        q,V=result(x,u,j,p,scaled=True)
        raw,g=phase_gradient(x,j,p,V)
        # Compare a secular solve with the full generalized eigenvectors.
        need(independent(x,k,j,p,q['sinr'])<1.e-9 and abs(raw-q['rate'])<1.e-8 and np.linalg.norm(g)<1.e-5 and
             max(abs(q[a]-z[a])for a in ('rate','zero','min_protected'))<1.e-7,'independent fixed phase')
        t=np.cos(np.arange(25)*1.6)
        p=np.exp(1j*t)
        _,V=result(x,u,k,p,scaled=True)
        _,g=phase_gradient(x,k,p,V)
        d=np.sin(np.arange(25)*1.1)
        a,b=[result(x,u,k,np.exp(1j*(t+sign*1.e-4*d)),scaled=True)[0]['rate']for sign in [-1,1]]
        differences.append(abs((b-a)/2.e-4-d@g))
    need(max(differences)<1.e-5 and max(data['differences'])<1.e-5,'envelope derivative')
    return n,max(differences)


if __name__=='__main__':
    print(check())
