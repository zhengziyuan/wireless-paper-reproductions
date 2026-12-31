"""Isolate the effect of the signs and conjugation at common QT/MM inputs.

This is an ablation of the W block at the initial scale, not an attempt to
recover the individual Manopt search histories of the original runs.
"""
import numpy as np
from channels import inputs, herm, need
from model import Scene, norm, apply, inner
from design import ordinary
from beam import candidate, quadratic, ldt, sensing


TESTS = (('saved',True,-1),('linear',False,-1),('mm',True,1),('corrected',False,1))


def first_beam(m,ids,steps=50):
    k = 3
    val = inputs(m,k,ids)
    x = Scene(val,(1,m),0,1.,10.,(0,0),archive=True)
    initial,p,r = ordinary(x)
    f = x.field(x.channels(r),p)
    start = x.metrics(initial,f,True)
    origin = start['utility']
    scale = 1./start['inv']
    # The first derivative of the touching surrogate must equal the
    # gradient of the original objective at the anchor.
    report = []
    for tag,conj,sign in TESTS:
        w = initial
        old = origin
        counts = np.zeros(len(w),int)
        for j in range(steps):
            eig,b,g,cap = quadratic(x,f,w,start['inv'],conj)
            new,nu,rhs = candidate(x,eig,b,g,w,cap,sign)
            if j==0:
                q,_ = ldt(x,f,w)
                touch = 2.*(rhs-q@w-apply(cap,w))
                gap = norm(touch-start['gw'])/np.maximum(1.,norm(start['gw']))
                lhs = q@new+apply(cap+nu,new)
                residual = norm(lhs-rhs)/np.maximum(1.,norm(rhs))
                step = x.metrics(new,f,beta=scale)['utility']-origin
            now = x.metrics(new,f,beta=scale)['utility']
            counts += (now<old-1.e-10)
            w = new
            old = now
        change = old-origin
        report.append(dict(test=tag,first_falls=int((step<-1.e-10).sum()),
                           all_falls=int(counts.sum()),rejected=int((change<-1.e-10).sum()),
                           first_change=float(step.mean()),final_change=float(change.mean()),
                           with_rejection=float(np.maximum(0.,change).mean()),
                           max_gradient_gap=float(gap.max()),median_gradient_gap=float(np.median(gap)),
                           linear_residual=float(residual.max())))
    need(report[-1]['all_falls']==0 and report[-1]['max_gradient_gap']<1.e-9,'corrected surrogate')
    return dict(m=m,draws=len(ids),steps=steps,schemes=report)


def historical_start():
    v = inputs(4,2,np.arange(1,101))
    h = []
    for dbm in (26,28,30,32,34):
        watts = 10.**((dbm-30)/10.)
        h.append(dict(dbm=dbm,watts=watts,old_initial=1.,ratio=1./watts))
    b = v['bu'][:20,:,:,2]
    a = v['br'][:20,:,2]
    d = v['rb'][:20,:,2]
    blocked = np.all(b>=0.,axis=(1,2))
    bridge = ((a<0.)&(d<0.)).any(axis=1)
    return dict(power=h,negative_front_no_direct=v['seed'][:20][blocked].tolist(),
                negative_front_no_direct_or_bridge=v['seed'][:20][blocked&~bridge].tolist())


def reproduce():
    """Replay all common starting points with the same numerical backend."""
    from pathlib import Path
    import json
    old=json.loads((Path(__file__).parent/'changes.json').read_bytes())
    rows=[first_beam(m,range(1,101))for m in range(4,9)]
    totals=np.zeros((4,3),int)
    biggest=0.
    for row,expected in zip(rows,old['rows'],strict=True):
        need(row['m']==expected['m'] and row['draws']==100 and row['steps']==50,'baseline sizes')
        for j,(s,t)in enumerate(zip(row['schemes'],expected['schemes'],strict=True)):
            need(s['test']==t['test'],'variant')
            for n,key in enumerate(('first_falls','all_falls','rejected')):
                totals[j,n]+=s[key]
                need(s[key]==t[key],'thresholded decreases')
            biggest=max(biggest,max(abs(s[n]-t[n])for n in
                       ('first_change','final_change','with_rejection')))
            need(s['linear_residual']<1.e-8,'beam KKT equation')
    need(biggest<1.e-6,'first-block ablation')
    q=historical_start()
    for field in ('negative_front_no_direct','negative_front_no_direct_or_bridge'):
        need(q[field]==old['early'][field],'blocked users in the initial plane')
    return totals,biggest


if __name__=='__main__':
    tab,err=reproduce()
    print('Rows are the historical pair, corrected linear term, corrected sensing sign and both changes.')
    print('Columns count first decreases, all decreases and negative final changes.')
    print(tab)
    print('Maximum difference across mean changes',err)
