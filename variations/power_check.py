"""Check the two individual power solves that stopped at the iteration limit.

Keep every original comparator. Evaluate each new proposal from the same
starting point. Recompute the fixed-design comparisons on the enlarged set.
"""
import argparse
import math
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import run
import echo_step as es
from audit_run import ROOT,require,load,digest
from sense import _eta,_REF,_score,_band,_replay,_compare
from compare_echo import entries
from robust_echo import fixed,knots


def dataset(first,second):
    a,b=[run.check(d)['sense'] for d in (first,second)]
    require(not set(a['values'])&set(b['values']),'use disjoint powers')
    groups=[d['payload']['evidence'] for d in (a,b)]
    require(groups[0]['scene']==groups[1]['scene'],'same geometry')
    pool=[u for g in groups for u in g['pool']]
    source=[digest((d/'sense.json').read_bytes()) for d in (first,second)]
    return groups,pool,source


def power_equations(model,control):
    """Nine loss equalities at a single noise level, one common angle removed."""
    import numpy as np
    stops=control['solver']['schedule']
    idx=model.idx[stops]
    z=1./model.eta
    # Reuse the two-end derivative kernel. Copy each loss twice with half
    # its price, then keep one value and Jacobian row per target.
    design=(np.full(2,z),np.ones(2))
    def diff(x,mu,hess=False):
        f,J,H=es._derivatives(x,np.repeat(.5*mu,2),idx,model.A,design,hess)
        return f[::2],J[::2],H
    def system(x,w,t,hessian=False):
        f,J,H=diff(x,w,hessian)
        return f,J,H,np.r_[w@J[:,1:],1.-w.sum(),f-t]
    x=np.asarray(control['phase'])
    f,J,_=diff(x,np.ones(9)/9)
    d=np.linalg.lstsq((J[1:,1:]-J[:1,1:]).T,-J[0,1:],rcond=1.e-12)[0]
    w=np.r_[1.-d.sum(),d]
    t=float(f.max())
    checks=es._test(diff,x,w)
    reason='budget'
    steps=[]
    for i in range(21):
        f,J,H,r=system(x,w,t,True)
        err=float(np.linalg.norm(r))
        step=dict(residual=err,worst_db=float(-10*f.max()/math.log(10.)),scale=0.)
        steps.append(step)
        if err<1.e-11:
            reason='residual'
            break
        if i==20:
            break
        M=np.zeros((665,665))
        M[:655,:655]=H[1:,1:]
        M[656:,:655]=J[:,1:]
        M[:655,656:]=J[:,1:].T
        M[656:,655]=M[655,656:]=-1.
        try:
            d=np.linalg.solve(M,-r)
        except np.linalg.LinAlgError:
            reason='singular'
            break
        dx,dt,dw=np.r_[0.,d[:655]],d[655],d[656:]
        a=min(1.,.5/max(float(np.max(abs(dx))),1.e-20))
        for j in range(18):
            proposal=x+a*dx,w+a*dw,t+a*dt
            rr=system(*proposal)[-1]
            if np.linalg.norm(rr)<(1.-1.e-4*a)*err:
                step['scale']=a
                x,w,t=proposal
                break
            a*=.5
        else:
            reason='line_search'
            break
    R=J[1:,1:]-J[:1,1:]
    Q=np.linalg.qr(R.T,mode='complete')[0][:,8:]
    small=float(np.linalg.svd(R,compute_uv=False)[-1])
    G=Q.T@(H[1:,1:]@Q)
    ev=np.linalg.eigvalsh((G+G.T)*.5)
    E=abs(model.response(*model.angles(x)))**4
    score=_score(E.tolist(),z)
    require(score['stops']==stops,'the best stop changed, do not assume a fixed active set')
    result=dict(phase=x.tolist(),multipliers=w.tolist(),level=float(t),residual=err,
                reason=reason,trace=steps,min_singular=small,tangent_min=float(ev[0]),
                negative=int(np.count_nonzero(ev<-1.e-9)),derivative_error=checks)
    es.assess(result,-score['value'],-control['solver']['worst_db'])
    return dict(record=result,score=score,echo=E.tolist())


def trust(model,u):
    """Return to the eight equalities, then test the true loss on the manifold."""
    import numpy as np
    stops=u['solver']['schedule']
    idx=model.idx[stops]
    design=(np.full(2,1./model.eta),np.ones(2))
    def at(x,weights=None):
        w=np.ones(9)/9 if weights is None else weights
        f,J,H=es._derivatives(x,np.repeat(.5*w,2),idx,model.A,design,weights is not None)
        return f[::2],J[::2],H
    def restore(x):
        x=x.copy()
        for n in range(11):
            f,J,_=at(x)
            d=f[1:]-f[0]
            if max(abs(d))<5.e-14:
                return x,n
            A=J[1:,1:]-J[0,1:]
            step,_,rank,_=np.linalg.lstsq(A,-d,rcond=1.e-11)
            if rank!=8 or np.linalg.norm(step)>.5:
                break
            x[1:]+=step
        return None,n
    x,k=restore(np.asarray(u['phase']))
    require(x is not None,'could not initialize the equalities')
    trace=[]
    radius=.5
    for i in range(65):
        f,J,_=at(x)
        D=J[1:,1:]-J[0,1:]
        p,_,rank,_=np.linalg.lstsq(D.T,-J[0,1:],rcond=1.e-11)
        require(rank==8,'lost rank during the trust-region step')
        w=np.r_[1.-p.sum(),p]
        Q=np.linalg.qr(D.T,mode='complete')[0][:,8:]
        g=w@J[:,1:]
        H=at(x,w)[2]
        G=Q.T@(H[1:,1:]@Q)
        eig,U=np.linalg.eigh((G+G.T)*.5)
        norm=float(np.linalg.norm(g))
        worst=float(f.max())
        row=dict(level=worst,radius=radius,norm=norm,minimum=float(eig[0]))
        trace.append(row)
        if norm<1.e-8 and eig[0]>1.e-9:
            reason='newton'
            break
        if i==64 or radius<1.e-7:
            reason='budget' if i==64 else 'radius'
            break
        h=(g@Q)@U
        s=es._ball(eig,h,radius)
        predicted=float(-s@(h+.5*eig*s))
        if not predicted>1.e-16:
            reason='roundoff'
            break
        candidate,n=restore(x+np.r_[0.,Q@(U@s)])
        row.update(predicted=predicted,restoration=n,accepted=False)
        if candidate is None:
            radius*=.25
            continue
        actual=worst-float(max(at(candidate)[0]))
        row.update(actual=actual)
        relative=actual/predicted
        if relative<.25:
            radius*=.25
        elif relative>.75 and np.linalg.norm(s)>.9*radius:
            radius=min(2.,2.*radius)
        if relative>.05:
            row['accepted']=True
            x=candidate
    result=power_equations(model,dict(u,phase=x.tolist()))
    result['fallback']=dict(initial=k,reason=reason,trace=trace)
    return result


def accept(v,threshold):
    return v['record']['positive_tangent'] and v['score']['value']>=threshold-1.e-8


def inspect_fallback(v):
    b=v['fallback']
    rows=b['trace']
    require(1<=len(rows)<=65 and 0<=b['initial']<=10 and b['reason'] in
            ('budget','radius','roundoff','newton'),'trust-region endpoint')
    for p,q in zip(rows,rows[1:]):
        require(p['predicted']>0. and p['radius']>0. and p['norm']>=0. and
                0<=p['restoration']<=10,'trust-region state')
        rho=p.get('actual',0.)/p['predicted']
        require(p['accepted']==(rho>.05),'trust-region acceptance')
        progress=p['actual'] if p['accepted'] else 0.
        require(abs(p['level']-progress-q['level'])<1.e-10,'trust-region step')
    require(abs(rows[-1]['level']*10./math.log(10.)+v['record']['trace'][0]['worst_db'])<1.e-8,
            'transition to the last equation solve')


def compare_again(groups,pool,renewed,restarts,recovered):
    controls=pool+renewed+restarts+recovered
    points=knots(controls)
    info=es.endpoints(points)
    scores=[]
    for j,g in enumerate(groups):
        for echo,proof,stage,index in entries(g):
            score=fixed(echo,points,proof['stops'])
            require(score['worst_db']>=proof['worst_db']-1.e-10,'reference weakened')
            scores.append(dict(group=j,index=index,stage=stage,old_loss=proof['worst_db'],expanded=score))
    return dict(n_controls=len(controls),chord=info,reference_band=_band(controls),frozen=scores),points


def solve(data):
    for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
              'VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[k]='1'
    sys.path.insert(0,str(ROOT))
    from solve_one import path_to
    path_to('mis')
    from sensing import Echo
    from maximin import improve
    import numpy as np
    groups,pool,source=data
    renewed=[]
    restarts=[]
    recovered=[]
    for i,u in enumerate(pool):
        model=Echo(dict(groups[0]['scene'],power_dbm=u['x']),_REF[u['law']])
        item=power_equations(model,u)
        renewed.append(item)
        # Side-by-side continuation of the first-order method on failed points.
        if not u['solver']['passed']:
            x,trace=improve(model,np.asarray(u['phase']),600)
            E=(abs(model.response(*model.angles(x)))**4).tolist()
            restarts.append(dict(index=i,phase=x.tolist(),echo=E,check=trace,
                                 score=_score(E,1./model.eta)))
        threshold=max([u['solver']['worst_db']]+[a['score']['value'] for a in restarts if a['index']==i])
        if not accept(item,threshold):
            recovered.append(dict(index=i,**trust(model,u)))
    diff,points=compare_again(groups,pool,renewed,restarts,recovered)
    # Keep the two existing robust designs frozen above. A fresh proposal
    # below is allowed to see the stronger reference, with the same stops.
    info=diff['chord']
    extra=[]
    if info['used']:
        for i,g in enumerate(groups):
            start=final_source(g,diff['frozen'][2*i+1])
            record,E=es.refine(model,start,info)
            proof=fixed(E,points,start['proof']['stops'])
            es.assess(record,proof['worst_db'],start['proof']['worst_db'])
            extra.append(dict(record=record,proof=proof,echo=E))
    return dict(scope='power_correction',source_files=source,renewed=renewed,restarts=restarts,recovered=recovered,
                comparison=diff,rebalanced=extra)


def final_source(group,expanded):
    p=group['robust']
    win=p['final']
    state=p['trials'][win['start']]
    if win['stage']=='smooth':
        phase=state['phase']
    else:
        phase=state['correction' if win['stage']=='newton' else 'continuation']['record']['phase']
    return dict(phase=phase,proof=expanded['expanded'])


def fields(phase,E):
    for r,s in zip(_replay(phase),E,strict=True):
        for a,b in zip(r,s,strict=True):
            require(a>0. and b>0. and math.isclose(a,b,rel_tol=3.e-8,abs_tol=2.e-9),'field')


def verify(data,out):
    groups,pool,source=data
    require(out['source_files']==source and out['scope']=='power_correction','input identity')
    renewed,restarts=out['renewed'],out['restarts']
    recovered=out['recovered']
    require(len(renewed)==len(pool),'individual comparisons')
    needed=[]
    for i,(u,v) in enumerate(zip(pool,renewed,strict=True)):
        threshold=max([u['solver']['worst_db']]+[a['score']['value'] for a in restarts if a['index']==i])
        if not accept(v,threshold):
            needed.append(i)
    require(needed==[v['index'] for v in recovered],'fallback required')
    for i,v,later in ([(j,r,False) for j,r in enumerate(renewed)]+
                      [(q['index'],q,True) for q in recovered]):
        u=pool[i]
        z=1./_eta(u['x'],u['law'])
        w=v['record']
        x,mu=w['phase'],w['multipliers']
        require(len(x)==656 and x[0]==u['phase'][0] and len(mu)==9,'phase and multipliers')
        fields(x,v['echo'])
        score=_score(v['echo'],z)
        _compare(v['score'],score)
        require(score['stops']==u['solver']['schedule'],'fixed stop')
        residual(w,score,z,False)
        require(abs(w['gap_db']+score['value'])<1.e-8,'loss sign')
        t=w['trace']
        require(1<=len(t)<=21 and t[-1]['scale']==0. and w['residual']==t[-1]['residual']
                and all(a['residual']>b['residual'] and 0.<a['scale']<=1.
                        for a,b in zip(t,t[1:])),'trace')
        require(w['reason'] in ('residual','budget','line_search','singular')
                and (w['reason']=='residual')==(w['residual']<1.e-11)
                and (w['reason']!='budget' or len(t)==21),'termination')
        if later:
            inspect_fallback(v)
        else:
            require(abs(t[0]['worst_db']-u['solver']['worst_db'])<1.e-7,'original score')
        require(abs(t[-1]['worst_db']-score['value'])<1.e-7,'final score')
        require(w['negative'] in range(648) and (w['tangent_min']<-1.e-9)==(w['negative']>0)
                and w['min_singular']>=0. and len(w['derivative_error'])==2
                and all(0<=a<2.e-5 for a in w['derivative_error']),'derivative checks')
        check=w.copy()
        es.assess(check,-score['value'],-u['solver']['worst_db'])
        require(check==w,'acceptance')
        print(i,u['x'],u['law'],'gain %.8g dB, residual %.3g, min eig %.3g'%(
              score['value']-u['solver']['worst_db'],w['residual'],w['tangent_min']),w['positive_tangent'])
    require([q['index'] for q in restarts]==[i for i,u in enumerate(pool) if not u['solver']['passed']],
            'first-order continuation set')
    for v in recovered:
        i=v['index']
        threshold=max([pool[i]['solver']['worst_db']]+[r['score']['value'] for r in restarts if r['index']==i])
        print('Fallback',i,len(v['fallback']['trace'])-1,v['fallback']['reason'],accept(v,threshold))
    for row in restarts:
        u=pool[row['index']]
        z=1./_eta(u['x'],u['law'])
        t=row['check']
        fields(row['phase'],row['echo'])
        score=_score(row['echo'],z)
        _compare(score,row['score'])
        require(t['schedule']==score['stops'] and 1<=t['steps']<=600 and
                t['return_reason'] in ('tolerance','line_search','budget','unresolved_direction')
                and (t['return_reason']!='budget' or t['steps']==600),'continuation stop')
        k=10./math.log(10.)
        require(abs(k*t['last']-score['value'])<1.e-7 and t['last']>=t['first']-1.e-10 and
                abs(k*t['first']-u['solver']['worst_db'])<1.e-7,'continuation scores')
        residual(dict(phase=row['phase'],**t),score,z,True)
        print('Additional first-order steps',row['index'],t['steps'],t['passed'])
    comparison,points=compare_again(groups,pool,renewed,restarts,recovered)
    _compare(out['comparison'],comparison)
    info=comparison['chord']
    require(len(out['rebalanced'])==(2 if info['used'] else 0),'chord validity')
    for i,u in enumerate(out['rebalanced']):
        q=final_source(groups[i],comparison['frozen'][2*i+1])
        w=u['record']
        fields(w['phase'],u['echo'])
        score=fixed(u['echo'],points,q['proof']['stops'])
        _compare(score,u['proof'])
        es.verify(w,q,info,score['worst_db'])
        print('Rebalanced',i,q['proof']['worst_db'],score['worst_db'],w['positive_tangent'])


def residual(w,score,z,original):
    mu=w['multipliers']
    t=0. if original else w['level']
    a=[-s*math.log(10.)/10. for s in score['per_target']]
    # A separate scalar implementation keeps all 656 gradient entries, even
    # for the original maximin stopping test (which fixes no phase).
    from cmath import exp
    p=[exp(1j*x) for x in w['phase']]
    g=[0.]*656
    f=[]
    for j,s in enumerate(score['stops']):
        idx=[20*(s//5+i//16)+s%5+i%16 for i in range(256)]
        v=p[:400]
        for i,n in enumerate(idx):
            v[n]*=p[400+i]
        Y=[]
        d=[]
        for theta in (30,50,70):
            l=2.*math.pi*math.sin(math.radians(theta))/3.
            for phi in (0,45,90):
                k=math.radians(phi)
                row=[u*exp(1j*l*((n//20)*math.cos(k)+(n%20)*math.sin(k))) for n,u in enumerate(v)]
                Y.append(row)
                d.append(abs(sum(row))**2)
        I=z+sum(h*h for k,h in enumerate(d) if k!=j)
        f.append(math.log(I/d[j]**2))
        for k,(r,h) in enumerate(zip(Y,d,strict=True)):
            F=sum(r).conjugate()
            c=-2./h if j==k else 2.*h/I
            v=[-2.*mu[j]*c*(F*b).imag for b in r]
            for n,b in enumerate(v):
                g[n]+=b
            for i,n in enumerate(idx):
                g[400+i]+=v[n]
    require(max(abs(b-c) for b,c in zip(a,f,strict=True))<1.e-8,'log loss')
    if original:
        slack=sum(pr*(max(f)-v) for pr,v in zip(mu,f,strict=True))
        require(abs(sum(mu)-1.)<1.e-9 and min(mu)>=0. and
                abs(slack-w['slack'])<1.e-8 and abs(math.hypot(*g)-w['gradient'])<1.e-8 and
                w['passed']==(w['gradient']<=1.e-5 and w['slack']<=1.e-6),'first-order test')
    else:
        r=math.hypot(*g[1:],1.-sum(mu),*(b-t for b in f))
        require(abs(w['residual']-r)<1.e-9,'equation residual')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('first',type=Path)
    p.add_argument('second',type=Path)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--out',type=Path)
    group.add_argument('--check',type=Path)
    a=p.parse_args()
    if not __debug__ or (a.out and (a.out.exists() or a.out.is_symlink())):
        p.error('enable assertions and use a fresh output')
    source=dataset(a.first.resolve(),a.second.resolve())
    q=solve(source) if a.out else load(a.check.read_bytes())
    verify(source,q)
    if a.out:
        run.write(a.out,run.encode(q))
