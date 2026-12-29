"""Independent checks of the four repaired phase subproblems. No solver required."""
import math
import numpy as np
from instant import HERE, read, close, physical, need
from rebuild import scene,stream,decode,norm,evaluate


def expressions(f,w,a,X):
    H=f['direct'][:,None,:]+np.einsum('umn,rm->urn',f['cascade'],X)
    Y=H@w
    n=len(X)
    factors=np.zeros((n,6))
    for u in range(6):
        others=[j for j in range(16) if j!=u]
        factors[:,u]=1+2*(a[u].conjugate()*Y[u,:,u]).real-abs(a[u])**2*(1+np.sum(abs(Y[u][:,others])**2,axis=1))
    vals=np.full(n,-np.inf)
    ok=np.min(factors,axis=1)>0
    vals[ok]=np.log(factors[ok]).sum(axis=1)/math.log(2)
    return vals


def lifted(f,w,a,V):
    # Direct sum over beams, independent of the batched construction in lifted.py.
    total=0.;D=np.zeros_like(V)
    for u in range(6):
        B=np.zeros_like(V)
        power=1-abs(a[u])**2
        for j in range(16):
            g=np.r_[f['cascade'][u]@w[:,j],f['direct'][u]@w[:,j]]
            if u==j:
                b=a[u].conjugate()*g
                B[:-1,-1]+=b[:-1]
                B[-1,:-1]+=b[:-1].conj()
                power+=2*b[-1].real
            else:
                B-=abs(a[u])**2*np.outer(g,g.conj())
        y=power+np.trace(B@V).real
        need(y>0,'positive log argument')
        total+=math.log2(y)
        D+=B/(y*math.log(2))
    return total,D


def check_one(cfg,p,out):
    i=p['index']
    need(i==out['index'] and p['iteration']==out['iteration']==len(p['history']),'saved position')
    phi,a,w,V,x=[decode(z) for z in (p['phi'],p['a'],p['w'],out['V'],out['selected'])]
    f,rng=scene(cfg,p['prior'])
    # Advance exactly through the supplied draw budget, even after selection.
    for n,normal in enumerate(stream(rng),1):
        if n==p['iteration']:
            z=normal
    need(rng.bit_generator.state==p['after'],'RNG cursor')
    sinr,rate,power,qt=evaluate(f,phi,w)
    close(rate,p['active']['hu_sum_rate'],'input rate')
    need(norm(qt-a)<1e-9 and norm(sinr-p['active']['sinr'])<1e-8,'QT receiver')
    need(abs(power-p['active']['total_power'])<1e-8 and norm(abs(phi)-1)<1e-10,'active power or phase')
    r=out['report']
    need(V.shape==(26,26) and norm(V-V.conj().T)<1e-11 and norm(np.diag(V)-1)<1e-11,'unit diagonal')
    ev,U=np.linalg.eigh(V)
    need(ev.min()>=-1e-11 and np.isfinite(ev).all(),'PSD')
    value,D=lifted(f,w,a,V)
    close(value,r['objective'],'SDP objective')
    y=np.asarray(r['dual'])
    slack=np.diag(y)-D
    need(np.linalg.eigvalsh(slack).min()>=-1e-12,'dual feasibility')
    gap=float(np.trace(slack@V).real)
    need(-1e-11<=gap<=1e-7,'bound over the full cone')
    close(gap,r['gap'],'tangent gap')
    close(r['upper'],gap+value,'dual upper bound')
    Z=(U*np.sqrt(np.maximum(ev,0)))@U.conj().T@z
    phases=np.conj(Z[:-1]/Z[-1])
    need(phases.shape==(25,1000) and np.min(abs(phases))>0,'normal projection')
    candidates=np.vstack([phi,(phases/abs(phases)).T,x])
    scores=expressions(f,w,a,candidates)
    need(r['candidates']==1000 and 0<=r['selected']<=1000,'candidate indexing')
    need(norm(abs(candidates)-1)<1e-10,'phase constraint')
    need(scores[:-1].max()<=scores[-1]+1e-8 and scores[-1]<=value+gap+1e-8,'rounded score')
    close(scores[-1],r['rounded'],'selected score')
    close(scores[0],r['incumbent'],'incumbent')
    s,t,pwr,_=evaluate(f,x,w)
    close(t,out['rate'],'physical objective')
    need(t>=scores[-1]-1e-9 and norm(s-out['sinr'])<1e-8 and physical([pwr,t,*s.tolist()]),'received SINRs')
    return gap


def verify(directory=HERE):
    cfg=read(directory/'setup.json')
    records=read(directory/'recovery.json')['records']
    need([r['index']for r in records]==[356,398,403,824],'retained failures')
    return [check_one(cfg,r,read(directory/f"phase-{r['index']}.json"))for r in records]


if __name__=='__main__':
    print('Maximum tangent gap',max(verify()))
