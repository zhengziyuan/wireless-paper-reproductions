"""Lower and upper SINR certificates over a continuous spacing interval."""
import heapq
import numpy as np
from mixture import NOISE,HIGH,unpack,responses,need,adj

PAD=2.e-11


def powers(field,x,V,q):
    g=responses(field(x),V)
    top=g.diagonal()*q
    bottom=NOISE+g@q-top
    need(top.min()>=0. and bottom.min()>=NOISE-1.e-11,'actual powers')
    return top,bottom


def chord_lower(field,a,b,q,left,right):
    # The spectral interpolation error for covariance i is at most
    # M_i h^2 / 8 where h is in metres. Separate the desired and
    # interfering beams. Use the same chord coordinate for both.
    e=field.M*((b-a)*1.e-3)**2/8.+PAD
    def test(r):
        return max(0.,float(np.min((r[0]-e*q)/(r[1]+e*(1.-q)))))
    return min(test(left),test(right))


def enclose(field,centre,radius,V,q,tolerance=2.e-6):
    """Tighten the least favorable interval first. Keep a dyadic partition."""
    need(100<=centre-radius<=centre+radius<=1000 and tolerance>0.,'pitch domain')
    need(q.shape==(15,) and q.min()>0. and abs(q.sum()-1.)<1.e-12,'power shares')
    need(V.shape==(16,15) and np.max(abs(np.linalg.norm(V,axis=0)-1.))<1.e-12,'beam norms')
    q=q/q.sum()
    V=V/np.linalg.norm(V,axis=0)
    leaves=[]
    history={}
    worst=(np.inf,None,None)
    def evaluate(x):
        nonlocal worst
        if x not in history:
            z=powers(field,x,V,q)
            ratio=z[0]/z[1]
            index=int(np.argmin(ratio))
            worst=min(worst,(float(ratio[index]),x,index))
            history[x]=z
        return history[x]
    def push(a,b):
        val=chord_lower(field,a,b,q,evaluate(a),evaluate(b))
        heapq.heappush(leaves,(val,a,b))
    push(centre-radius,centre+radius)
    while worst[0]-leaves[0][0]>tolerance:
        v,a,b=heapq.heappop(leaves)
        c=.5*(a+b)
        need(a<c<b and len(leaves)<40000,'subdivision limit')
        push(a,c)
        push(c,b)
    return dict(lower=leaves[0][0],sample=worst[0],pitch=worst[1],user=worst[2],
                nodes=sorted(history))


def dual_check(field,grid,mix,witness):
    """Positive semidefinite upper bound with a separate mixture per user."""
    p,q,V=unpack(witness)
    mix=np.array(mix)
    need(mix.shape==(15,len(grid)) and mix.min()>=0. and
         abs(mix.sum(axis=1)-1.).max()<1.e-12,'receiver mixtures')
    cov=np.stack([field(u)for u in grid])
    mixed=np.einsum('ki,ikab->kab',mix/mix.sum(1,keepdims=True),cov)
    need(p.shape==(15,) and min(p)>0. and abs(p.sum()-1.)<1.e-12,'prices')
    p=p/p.sum()
    gram=NOISE*np.eye(len(V))+np.sum(p[:,None,None]*mixed,0)
    target=witness['upper']
    f=target/(1.+target)
    bound=f*gram-p[:,None,None]*mixed
    gap=float(np.linalg.eigvalsh((bound+adj(bound))/2.).min())
    need(gap>0.,'dual sign')
    return gap


def advantage(field,c,r,V,q,tolerance=2.e-8):
    """Certify min_{pitch,user}(desired / gamma - interference)."""
    need(100<=c-r<=c+r<=1000 and tolerance>0.,'interval')
    need(np.all(q>0.) and abs(q.sum()-1.)<1.e-10 and q.shape==(15,),'positive allocation')
    need(V.shape==(16,15) and np.max(abs(np.linalg.norm(V,axis=0)-1.))<1.e-10,'unit directions')
    V=V/np.linalg.norm(V,axis=0)
    q=q/q.sum()
    mu=field.M*(q/HIGH+1.-q)
    values={}
    heap=[]
    worst=(np.inf,None,None)
    def users(x):
        nonlocal worst
        if x not in values:
            z,w=powers(field,x,V,q)
            t=z/HIGH-(w-NOISE)
            i=int(np.argmin(t))
            worst=min(worst,(float(t[i]),x,i))
            values[x]=t
        return values[x]
    def push(a,b):
        e=mu*((b-a)*1.e-3)**2/8.+PAD
        floor=float((np.minimum(users(a),users(b))-e).min())
        heapq.heappush(heap,(floor,a,b))
    push(c-r,c+r)
    while worst[0]-heap[0][0]>tolerance:
        low,a,b=heapq.heappop(heap)
        m=.5*(a+b)
        need(a<m<b and len(heap)<40000,'gap refinement')
        push(a,m)
        push(m,b)
    return dict(lower=heap[0][0],tested=worst[0],pitch=worst[1],user=worst[2],
                nodes=sorted(values))

