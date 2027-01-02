"""Independent conditional moment and price check for all finite-ray controls."""
from dense_links import np,need,fields,Channel,finite
from power import TOL
from wave_solve import ARCH,METHODS,SEEDS,codes


def decode(rec,point,method,cfg,original,delta):
    """Evaluate the stored coefficients with explicit dense covariances."""
    jn,un,n=cfg.counts
    direct=method.endswith('NoRIS')
    ch=original[direct]
    beam=method.startswith('AP')
    tts='TTS' in method
    src=point['AP-AO']if method.endswith('PA')else rec
    phase=ch.default if direct else np.exp(1j*np.asarray(src['angles']))
    need(phase.shape==(un,cfg.cells),'six command rows')
    gt=ch.t*delta['t']
    mean=ch.d*delta['d']
    noise=1.+ch.gv+abs(ch.gd+np.sum(ch.gr*delta['gr']*ch.r*phase,axis=-1))**2
    p=np.asarray(rec['coeff'])
    t,rho=np.asarray(rec['t']),np.asarray(rec['rho'])
    need(p.shape==(jn,un)and t.shape==(un,)and rho.shape==(jn+1,),'price shapes')
    need(min(t)>=0. and min(rho)>=0. and p.min()>=0. and
         max(abs(t.sum()-1.),abs(rho.sum()-1.))<1.e-8,'price simplices')
    prices=t/noise
    watts=np.zeros(jn);leakage=0.
    signal=np.zeros(un);total=noise.copy()
    fraction=0.
    eye=np.eye(n)
    for j in range(jn):
        T=np.outer(gt[j],gt[j].conj())+ch.tv[j]*eye
        Q=[];fourth=[];H=[]
        for i in range(un):
            U=ch.a[j,i,:,None]*ch.b[j,i,None,:]*delta['incident'][j,i]
            y=U@(ch.r[i]*phase[i])
            h=mean[j,i]+y
            B=ch.rv*U@U.conj().T
            s2=np.vdot(ch.r[i],ch.r[i]).real
            f=ch.dv[j,i]+ch.av[j,i]*(s2+ch.m*ch.rv)
            H.append(h)
            Q.append(np.outer(h,h.conj())+B+f*eye)
            if tts:
                tr=np.trace(B).real
                q=np.vdot(h,h).real+tr
                square=q*q+np.trace(B@B).real+2*np.vdot(h,B@h).real
                mixed=q*f+ch.av[j,i]*ch.rv*(tr+2*np.vdot(y,h).real)
                f2=f*f+ch.av[j,i]**2*ch.rv*(ch.m*ch.rv+2*s2)
                fourth.append(square+2*(n+1)*mixed+n*(n+1)*f2)
        Q=np.stack(Q)
        if beam:
            M=np.tensordot(prices,Q,axes=1)+rho[0]/cfg.limit*T+rho[j+1]/cfg.power*eye
            L=np.linalg.cholesky((M+M.conj().T)*.5)
            x=np.linalg.solve(L,np.asarray(H).T)
            v=np.linalg.solve(L.conj().T,x)
            v/=np.linalg.norm(v,axis=0)
            fraction=max(fraction,float(np.max(prices*np.sum(abs(x)**2,axis=0))))
        for k in range(un):
            vec=v[:,k] if beam else H[k]
            C=Q[k]if tts else np.outer(vec,vec.conj())
            tx=np.trace(C).real
            useful=tx**2 if tts else abs(np.vdot(H[k],vec))**2
            protected=np.vdot(T,C).real
            power=np.einsum('uab,ba->u',Q,C).real
            if tts:power[k]=fourth[k]
            denom=prices@power+rho[0]*protected/cfg.limit+rho[j+1]*tx/cfg.power
            rate=prices[k]*useful/denom
            if beam:need(abs(rate-prices[k]*np.vdot(x[:,k],x[:,k]).real)<1.e-9,'Rayleigh ratio')
            fraction=max(fraction,float(rate))
            total+=p[j,k]*power
            signal[k]+=p[j,k]*useful
            watts[j]+=p[j,k]*tx
            leakage+=p[j,k]*protected
    need(0.<fraction<1. and min(total-signal)>0.,'finite field values')
    return signal/(total-signal),fraction/(1.-fraction),watts,leakage


def check_row(row,cfg,index):
    key=('S'if cfg.single else 'M')+format(index,'03d')
    need(row['profile']=='exact'and row['settings']==cfg.fields()and row['id']==index and
         row['key']==key and row['attempts']==SEEDS,'row identity')
    point=row['methods']
    need(set(point)==set(ARCH if cfg.single else METHODS),'covered methods')
    raw,_=fields(cfg,'sphere')
    original=[Channel(cfg,d,raw)for d in (False,True)]
    delta,_=finite(cfg)
    tags=list(ARCH)if cfg.single else ['AP-AO','MR-S-TS','MR-TTS-TS']
    need(set(tags)==set(row['history']),'phase branches')
    stops=[];certs=[]
    for name in tags:
        hist=row['history'][name]
        for seed,step,value,gap in hist['power']:
            need(-1.e-9<=gap<=TOL and value>0. and -1<=seed<SEEDS,'intermediate bracket')
        ctrl=point[name]['control']
        trials=ctrl['trials']
        need([s['seed']for s in trials]==list(range(SEEDS)),'initial conditions')
        best=max(trials,key=lambda a:(a['ok'],a['value']))
        need(best['seed']==ctrl['winner'] and abs(best['value']-point[name]['value'])<1.e-9,
             'winner')
        for j,trial in enumerate(trials):
            part=[x for x in hist['power']if x[0]==j]
            count=trial.get('outer',2)
            need([x[1]for x in part]==list(range(1,count+1))and
                 abs(part[-1][2]-trial['value'])<1.e-10 and
                 abs(max(v[3]for v in part)-trial['max_power_gap'])<1.e-11,'trial endpoint')
            stops.append(dict(case=key,method=name,seed=j,selected=int(ctrl['winner']==j),
                         stopped=int(trial['ok']),steps=trial['steps'],calls=trial['calls'],
                         residual=trial['residual'],failed=trial['failed'],inner=count,
                         power_gap=trial['max_power_gap'],value=trial['value']))
    for name,r in point.items():
        a,b,c,d=decode(r,point,name,cfg,original,delta)
        gap=(b-min(a))/max(1.,b)
        errors=(float(max(abs(a-r['sinr']))),float(abs(min(a)-r['value'])),float(abs(b-r['upper'])),
                float(max(abs(c-r['power']))),float(abs(d-r['gt'])))
        need(r['certified'] and min(a)>0. and max(c)<=cfg.power+1.e-7 and d<=cfg.limit+1.e-8,
             ('endpoint constraints',key,name,errors))
        need(max(errors)<1.e-6 and abs(gap-r['gap'])<1.e-7 and -1.e-8<=gap<TOL+1.e-8,
             ('independent coefficient check',key,name,errors,gap))
        certs.append(dict(case=key,method=name,minimum=r['value'],upper=r['upper'],gap=r['gap'],
                measured_min=float(min(a)),measured_upper=float(b),peak_w=float(max(c)),gt=float(d),
                budget_w=cfg.power,cap=cfg.limit,largest_error=max(errors)))
    return certs,stops
