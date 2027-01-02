"""Small physical examples with independent upper bounds on the attainable SNR.

A four- or two-cell aperture has at most four free phase angles after removing
the common phase. Each angular box includes every possible choice of offsets.
"""
from itertools import product,combinations
import numpy as np
from aperture import unpack,need,read,HERE,COMM,squared
from communication import Downlink,SNR
from comm_grid import parse,load


def setup(model):
    need(model.n in (0,1) and model.k==4,'small instances only')
    m=model.m;d=m-1+model.n
    dphi=np.zeros((model.offsets,m,d))
    dphi[:,1:,:m-1]=np.eye(m-1)
    if model.n:
        for j,ij in enumerate(model.idx[:,0]):dphi[j,ij,-1]=1.
    i,j=np.triu_indices(m,1)
    # The six differences (one for M=2) reconstruct the instantaneous power.
    b=np.angle(model.A[:,i]*model.A[:,j].conj())
    T=dphi[:,i]-dphi[:,j]
    return b,T


def mixtures(k,weights):
    w=np.array(list(product((0,1),repeat=k)),float)[1:]
    w/=np.sum(w,axis=1,keepdims=True)
    for t in (weights,weights[::-1]):
        v=np.maximum(t,0.)
        if v.sum()>0:w=np.vstack((w,v/v.sum()))
    return w


def evaluate(model,x,r,pre,w,lower):
    b,T=pre
    n=len(x)
    bound=abs(T).sum(axis=2)*r
    # Last axes are user, position, unordered pair of aperture cells.
    a=b[None,:,None,:]+(x@T.reshape(-1,T.shape[-1]).T).reshape(n,1,*T.shape[:2])
    z=np.cos(a)
    v=model.m+2*z.sum(axis=-1)
    direct=v.max(axis=2).min(axis=1)
    # Each pair is a cosine on a closed angular interval.
    p=np.remainder(a+np.pi,2*np.pi)-np.pi
    c=np.cos(np.maximum(0.,abs(p)-bound))
    cos_box=model.m+2*c.sum(axis=-1)
    # For any member of this cube, the first-order Taylor term has the
    # same angle vector across users. |cos''| <= 1 bounds the remainder.
    g=-2.*np.einsum('nkoj,ojd->nkod',np.sin(a),T)
    y=v+np.sum(bound**2,axis=-1)
    linear=y+r*abs(g).sum(axis=-1)
    mx=np.minimum(cos_box,linear)
    ub=mx.max(axis=2).min(axis=1)
    live=np.flatnonzero(ub>=lower)
    if len(live):
        # Use the most promising gradient for each user. A different offset
        # can only increase the affine majorant by the indicated L1 term.
        j=mx[live].argmax(axis=2)
        G=g[live[:,None],np.arange(model.k)[None,:],j]
        extra=y[live]+r*np.abs(g[live]-G[:,:,None,:]).sum(axis=-1)
        extra[mx[live]<lower]=-np.inf
        height=np.max(extra,axis=2)
        support=(height@w.T)+r*np.abs(w@G).sum(axis=-1)
        ub[live]=np.minimum(ub[live],np.min(support,axis=1))
    return direct,ub


def branch(code,t,delta=3.e-7,max_boxes=3500000):
    m,n,k=parse(code)
    a=Downlink(m,n,k)
    pre=setup(a)
    w=mixtures(k,t['certificate']['multipliers'])
    d=a.size-1
    low=t['score']/SNR
    phase=np.angle(unpack(t['phi']))
    best=np.r_[phase[1:]-phase[0],np.angle(unpack(t['theta']))]
    origin=low
    centers=np.zeros((1,d))
    offsets=np.array(list(product((-1.,1.),repeat=d)))
    stack=[];count=0
    # The absolute guard accounts for floating point trigonometric evaluation.
    # This is numerical bounding, not directed-rounding interval arithmetic.
    guard=1.e-9
    upper=low
    radius=np.pi
    while len(centers):
        if count+len(centers)>max_boxes:break
        count+=len(centers)
        pending=[]
        for i in range(0,len(centers),2048):
            x=centers[i:i+2048]
            v,ub=evaluate(a,x,radius,pre,w,low-guard)
            j=np.argmax(v)
            if v[j]>low:
                low=float(v[j])
                best=x[j].copy()
            ub+=guard
            cand=np.where(ub>low+delta/SNR)[0]
            if len(cand)<len(v):
                upper=max(upper,float(ub[ub<=low+delta/SNR].max()))
            if len(cand):pending.append(x[cand])
        stack.append([len(centers),sum(len(v)for v in pending),low*SNR,upper*SNR])
        if not pending:
            centers=[]
            break
        radius/=2
        centers=(np.vstack(pending)[:,None,:]+radius*offsets).reshape(-1,d)
    score=float(a.choose(np.r_[0.,best])[0].min())*SNR/a.scale
    need(abs(score-low*SNR)<1.e-9,'witness')
    finished=not len(centers)
    if finished:need(upper<=low+delta/SNR+guard,'final tolerance')
    return dict(code=code,boxes=count,finished=finished,radians=best.tolist(),
            starting=origin*SNR,lower=score,upper=max(low,upper)*SNR if finished else None,
            target=delta,progress=stack,remaining=len(centers))


def small_states(z):
    examples=['1x2-1x1-4','2x1-1x1-4','2x2-1x1-4','1x2-0x0-4','2x1-0x0-4','2x2-0x0-4']
    return {code:branch(code,z[code])for code in examples}


def pair_controls(z):
    # With one row and cosine across columns there are two distinct phase
    # responses for K=4. Reuse the two-direction theorem on these responses.
    import sys
    sys.path.insert(0,str(COMM/'preprint'))
    from pair_users import optimum
    from beams import patterns
    pair=read(COMM/'preprint/two.json')
    records=[]
    for q in pair:
        state=q['state']
        m=state['ms1'][::-1];n=state['ms2'][::-1]
        records.append((2,m,n,q))
    for width in (36,16,4):
        q=optimum([64,1],[width,1],(-60.,-20.))
        records.append((4,[1,64],[1,width],q))
    out=[]
    for k,m,n,q in records:
        state=q['state']
        p=unpack(state['phi']).reshape(m[::-1]).T.ravel()
        t=unpack(state['theta']).reshape(n[::-1]).T.ravel()
        model=Downlink(m,n,k)
        power=SNR*squared(model.response(p,t))
        expected=patterns(state,np.linspace(-60.,60.,k))
        r=m[0]-n[0]+1;c=m[1]-n[1]+1
        need(max(abs(power-expected.reshape(k,c,r).transpose(0,2,1).reshape(k,-1)).ravel())<1.e-9,
             'translation order')
        optimum_value=q['peak']
        need(abs(float(power.max(axis=1).min())-optimum_value)<1.e-9,'pair control')
        code=f'{m[0]}x{m[1]}-{n[0]}x{n[1]}-{k}'
        need(z[code]['score']<=optimum_value+1.e-8,'feasible upper')
        out.append(dict(code=code,attained=z[code]['score'],peak=optimum_value,
                        pairs=q['offsets']**2,choices=q['choices'],state=state))
    return out


if __name__=='__main__':
    z={**load('fixed'),**load('users')}
    for name,q in small_states(z).items():print(name,q['lower'],q['upper'])
    for q in pair_controls(z):print(q['code'],q['attained'],q['peak'])
