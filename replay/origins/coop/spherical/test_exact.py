"""Regression in the rank-one limit, path evaluation and gradient tests."""
import json
from dense_links import (np,need,fields,finite,FullProblem,phase_block,Channel,
                         Dense,Problem,HERE)
from angles import ap_objective
from wave_paths import full,held
from wave_solve import codes


def check(seed=30601):
    rng=np.random.default_rng(seed)
    checks=[]
    def compare(tag,left,right,limit=1.e-9):
        x,y=np.asarray(left),np.asarray(right)
        need(x.shape==y.shape,'shape '+tag)
        change=float(np.max(abs(x-y))/max(1.,np.max(abs(x)),np.max(abs(y))))
        need(change<=limit,(tag,change,limit))
        checks.append((tag,change))
    def derivative(tag,func,phase):
        val,d=func(phase)
        for _ in range(3):
            z=rng.normal(size=phase.shape)
            z/=np.linalg.norm(z)
            h=2.e-4
            def f(i):return func(phase*np.exp(1j*i*h*z))[0]
            slope=(8*(f(1)-f(-1))-(f(2)-f(-2)))/(12*h)
            expected=np.sum(z*d)
            compare(tag,expected/max(1.,abs(val)),slope/max(1.,abs(val)),2.e-7)
    def circular(shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)

    lookup={}
    for _,_,cfg in codes():
        stamp=(cfg.antenna_shape,cfg.cells)
        if stamp not in lookup or cfg.leo_db==20:lookup[stamp]=cfg
    need(len(lookup)>=4,'array coverage')
    dense_effect=[]
    for cfg in lookup.values():
        raw,_=fields(cfg,'sphere')
        corr,_=finite(cfg)
        old=Channel(cfg,False,raw)
        J,K,N,M=old.j,old.u,old.n,old.m
        mask=np.exp(1j*rng.normal(size=(K,M)))
        v=circular((J,K,N))/np.sqrt(N*K*2.)
        price=rng.dirichlet(np.ones(K))
        rho=rng.dirichlet(np.ones(J+1))
        for kind,delta in [('tangent',{k:np.ones_like(z)for k,z in corr.items()}),
                          ('orbital',corr),
                          ('artificial',{k:np.exp(1j*rng.normal(size=z.shape))for k,z in corr.items()})]:
            ch=Dense(cfg,False,raw,delta)
            state=ch.moments(mask)
            ref=old.moments(mask)
            nom=(kind=='tangent')
            trace2=np.trace(ch.B,axis1=-2,axis2=-1).real**2
            defect=1.-np.sum(abs(ch.B)**2,axis=(-2,-1))/trace2
            if nom:
                compare('rank-one',defect,np.zeros_like(defect))
                compare('state',state.h,ref.h)
                compare('covariance',ch.cov,old.cov)
            else:
                dense_effect.append((kind,float(max(defect.ravel()))))
            sig,den,_,_=state.active(v)
            for i in range(K):
                f=phase_block(ch,v,i)
                value,g=f(mask[i])
                compare('phase-ratio',value,sig[i]/den[i])
                derivative('AP gradient',f,mask[i])
                if nom:
                    y,d=ap_objective(old,v,i)(mask[i])
                    compare('AP value',value,y)
                    compare('AP rank-one derivative',g,d)
            for tts in (None,False,True):
                mr=None if tts is None else state.mr(tts)
                fix=FullProblem(state,mr).matrix(price,rho)
                if nom:
                    copy=Problem(ref,None if tts is None else ref.mr(tts)).matrix(price,rho)
                    for k in ('signal','total','cost'):
                        compare('price coefficients',getattr(fix,k),getattr(copy,k))
                p=rng.uniform(.05,.9,(J,K))
                if tts is not None:
                    p=p/mr.power
                    a,b=rng.normal(size=(2,K));c=float(rng.normal());d=rng.normal(size=J)
                    def phi(command):
                        policy=ch.moments(command).mr(tts)
                        signal,noise,total,gt=policy.metrics(p)
                        return a@signal+b@noise+c*gt+d@total,policy.derivative(p,a,b,c,d)
                    derivative('MR-TTS gradient'if tts else 'MR-S gradient',phi,mask)
                    if nom:
                        grad=ref.mr(tts).derivative(p,a,b,c,d)
                        compare('MR rank-one derivative',grad,phi(mask)[1])
                    vectors=state.h*np.sqrt(p)[...,None]
                    own=mr.metrics(p)
                else:
                    vectors=v
                    own=state.active(v)
                test=full(ref,bool(tts),p,vectors,delta)
                result=held(state,bool(tts),p,vectors)
                compare('independent fourth moment'if tts else 'independent powers',
                        [test[k]for k in test],[result[k]for k in test])
                if tts is False:
                    for i,j in zip(own,state.active(vectors),strict=True):
                        compare('statistical matched beam',i,j)
    need(min(x for k,x in dense_effect if k=='artificial')>.2,'deliberately nonseparable controls')
    return dict(seed=seed,geometries=len(lookup),checks=len(checks),
                maxima={k:max(x for t,x in checks if k==t)for k in sorted(set(s for s,_ in checks))},
                nonseparability={k:max(x for t,x in dense_effect if t==k)for k in ('artificial','orbital')})


if __name__=='__main__':
    print(json.dumps(check(),indent=2,allow_nan=False))
