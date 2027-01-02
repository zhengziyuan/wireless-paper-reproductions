"""Joint two-layer sensing with simultaneous echoes and independent slots."""
import math
import numpy as np
from aperture import Array,read,SENSE,need,steering,rays,squared,pack,unpack
from maximin import stationarity,improve

DECLARED=10.**(-73.88/10.)
RECOVERED=(.04*.0016)**2/.001
PITCH=1./3.


def sample(k,a,b):
    return np.linspace(a,b,k) if k>1 else np.array([.5*(a+b)])


def targets(scene):
    az=sample(scene['Kphi'],0.,90.)
    el=sample(scene['Ktheta'],30.,70.)
    return np.column_stack((np.tile(az,len(el)),np.repeat(el,len(az))))


def chirp(scene):
    m,n=scene['ms1'][0],scene['ms2'][0];gap=m-n
    if not gap:return None
    def z(side):
        return np.sum(np.indices((side,side))**2,axis=0).ravel()*np.pi*PITCH/gap
    return np.r_[-z(m),z(n)]


def analytic_schedule(scene):
    gap=scene['ms1'][0]-scene['ms2'][0]
    need(gap>0,'distinct aperture sizes')
    pos=np.floor(gap*rays(*targets(scene).T)+.5+1.e-13).astype(int)
    return pos[:,0]*(gap+1)+pos[:,1]


def level(scene,ref):
    return ref*10.**((scene['power_dbm']-30.)/10.)


class Echo(Array):
    def __init__(self,scene,ref=DECLARED):
        self.scene=scene
        self.eta=level(scene,ref)
        self.angles_deg=targets(scene)
        self.direction=rays(*self.angles_deg.T)
        a=steering(scene['ms1'],self.direction,PITCH,False)
        super().__init__(scene['ms1'],scene['ms2'],a)
        self.opponents=1.-np.eye(self.k)

    def payout(self,F):
        power=squared(F)
        echo=self.eta*power**2
        # No target contributes to its own interference sum.
        return np.log(np.maximum(echo,1.e-300))-np.log1p(self.opponents@echo)

    def gradient(self,x,selected):
        phi,theta=self.angles(x)
        cells=self.idx[selected]
        W=np.broadcast_to(phi,(self.k,self.m)).copy()
        W[self.target[:,None],cells]*=theta
        F=W@self.A.T
        power=squared(F)
        desired=np.diag(power)
        den=1.+self.eta*(np.sum(power**2*self.opponents,axis=1))
        f=np.log(np.maximum(1.e-300,self.eta*desired**2))-np.log(den)
        c=-self.eta*power*self.opponents/den[:,None]
        c[self.target,self.target]=1./np.maximum(desired,1.e-150)
        g=-4.*np.imag(W*((c*F.conj())@self.A))
        return f,np.column_stack((g,g[self.target[:,None],cells]))

    def metrics(self,x,schedule=None):
        p,t=self.angles(x)
        F=self.response(p,t)
        actual=self.payout(F)
        ids=actual.argmax(axis=1) if schedule is None else np.array(schedule)
        z=actual[self.target,ids]
        decision=10./np.log(10.)*z
        echo=squared(F)**2*self.eta
        level=echo[self.target,ids]
        inter=(self.opponents@echo)[self.target,ids]
        need(np.max(abs(np.log10(np.maximum(level,1.e-300)/(1.+inter))*10-decision))<1.e-8,'echo ratio')
        return dict(schedule=ids.tolist(),per_target=decision.tolist(),worst=float(decision.min()),
                    snr=(10*np.log10(np.maximum(level,1.e-300))).tolist(),
                    interference=inter.tolist(),offset_count=len(set(ids.tolist())))


def simplex(weights):
    n=len(weights)
    t=np.sort(weights)[::-1]
    d=(np.cumsum(t)-1.)/np.arange(1,n+1)
    threshold=d[np.flatnonzero(t>d)[-1]]
    return np.maximum(0.,weights-threshold),threshold


def envelope(f,multipliers,penalty):
    # Eliminate the scalar epigraph variable from
    # -eta + ||[lambda+rho*(eta-f)]+||^2/(2*rho).
    # The resulting nonnegative weights sum to one. Center the calculation
    # to protect the differences between close targets.
    low=f.min()
    w,t=simplex(multipliers-penalty*(f-low))
    eta=float(low-t/penalty)
    value=-eta+.5*(w@w)/penalty
    need(abs(w.sum()-1.)<1.e-8,'epigraph derivative')
    return value,w,eta


def augmented(model,x,outer=12,inner=65):
    from scipy.optimize import minimize
    # The schedule maximizing each target also minimizes its AL term.
    # Ranking candidates always uses their feasible objective.
    scores,_=model.choose(x)
    best=float(min(scores));leader=x.copy()
    dual=np.zeros(model.k)
    rho=1.
    old=math.inf
    trace=[]
    for i in range(outer):
        def cost(y):
            values,offsets=model.choose(y)
            f,J=model.gradient(y,offsets)
            value,w,_=envelope(f,dual,rho)
            return value,-w@J
        init=cost(x)[0]
        r=minimize(cost,x,jac=True,method='L-BFGS-B',options=dict(maxiter=inner,
               gtol=1.e-7,ftol=1.e-13,maxls=30,maxcor=12))
        probe=cost(r.x)[0]
        if probe<=init+1.e-13:x=r.x
        f,idx=model.choose(x)
        v,w,eta=envelope(f,dual,rho)
        dist=float(np.max(abs(w-dual))/rho)
        norm=float(np.linalg.norm(cost(x)[1]))
        true=float(min(f))
        trace.append(dict(rho=rho,eta=eta,violation=float(max(0.,eta-true)),complementarity=dist,
             gradient=norm,achieved=true,steps=int(r.nit),status=int(r.status),calls=int(r.nfev)))
        if true>best:best=true;leader=x.copy()
        if dist<=1.e-6 and norm<=1.e-5:break
        if dist>.75*old:rho=min(2.*rho,1.e5)
        dual=w;old=dist
    return leader,trace


def random_starts(model,n,chunk=64):
    # The legacy portable stream generates the placement weights first.
    # They are unused by the exact conditional maximization.
    modulus=2147483647
    seed=241219071
    step=model.k*model.offsets+model.size
    stride=pow(16807,step,modulus)
    state=pow(16807,step-model.size,modulus)
    scale=[]
    for _ in range(model.size):
        state=16807*state%modulus
        scale.append(state)
    mult=np.array(scale,dtype=np.int64)
    for i in range(0,n,chunk):
        init=[]
        for j in range(i,min(i+chunk,n)):
            init.append(seed)
            seed=seed*stride%modulus
        need(min(init)>0,'portable seed')
        rows=np.array(init,dtype=np.int64)[:,None]*mult%modulus
        yield i,(rows/modulus)*(2.*np.pi)


def rough(models,count=6000):
    # Evaluate both normalization conventions on identical physical fields.
    model=models[0]
    bank=[[]for _ in models]
    candidates=[[]for _ in models]
    for first,x in random_starts(model,count):
        F=model.fields(*model.angles(x))
        for kind,law in enumerate(models):
            vals=np.max(law.payout(F),axis=-1).min(axis=1)
            bank[kind].extend(vals.tolist())
            entries=candidates[kind]
            for j in np.argsort(-vals,kind='stable')[:5]:
                entries.append((float(vals[j]),int(j)+first,x[j]))
            entries.sort(key=lambda v:-v[0])
            del entries[5:]
    return [(np.array(b),c)for b,c in zip(bank,candidates,strict=True)]


def optimize(model,scores,initial,top=2,outer=12,inner=65,cap=220):
    a=chirp(model.scene)
    controls=None
    trials=[(q[1],q[2])for q in initial[:top]]
    if a is not None:
        original=model.metrics(a,analytic_schedule(model.scene))
        greedy=model.metrics(a)
        need(greedy['worst']>=original['worst']-1.e-8,'best-offset dominance')
        controls=dict(analytic=original,assigned=greedy)
        trials.append(('analytic',a))
    elif model.offsets==1:
        # A single offset is just one stationary aperture. A sum of
        # steering directions provides a useful fair initialization.
        p=-np.angle(model.A.sum(axis=0))
        trials.append(('stationary',np.r_[p,np.zeros(model.n)]))
    rows=[];best=-math.inf
    for name,x in trials:
        before=float(min(model.choose(x)[0]))
        start,trace=augmented(model,x,outer,inner)
        final,z=improve(model,start,cap)
        near=trace[-1]
        rows.append(dict(start=name,before=before,after_AL=z['first'],last=z['last'],
             stop=z['return_reason'],steps=z['steps'],gradient=z['gradient'],gap=z['slack'],
             inner_caps=sum(t['status']==1 for t in trace),inner_other=sum(t['status']not in (0,1)for t in trace),
             outer=len(trace),outer_pass=bool(near['gradient']<=1.e-5 and near['complementarity']<=1.e-6)))
        if z['last']>best:
            best=z['last'];chosen=name;point=final;history=trace;cert=z
    phi,theta=model.angles(point)
    sol=model.metrics(point)
    need(abs(sol['worst']-10*best/np.log(10))<1.e-7 and best+1.e-8>=scores.max(),'selected score')
    if controls is not None:need(sol['worst']+1.e-8>=controls['assigned']['worst'],'analytic baseline')
    return dict(level=float(model.eta),count=len(scores),selected=chosen,controls=controls,
                initial_db=(10*np.quantile(scores,[0.,.25,.5,.75,1.])/np.log(10.)).tolist(),
                phi=pack(phi),theta=pack(theta),selected_AL=history,trials=rows,
                certificate=cert,solution=sol)


def solve(scene,count=6000,top=2,outer=12,inner=65,cap=220):
    models=[Echo(scene,r)for r in (DECLARED,RECOVERED)]
    batch=rough(models,count)
    design={}
    for kind,law,(z,c) in zip(('single_PRI','archive'),models,batch,strict=True):
        d=optimize(law,z,c,top,outer,inner,cap)
        x=np.angle(np.r_[unpack(d['phi']),unpack(d['theta'])])
        other=models[1]if kind=='single_PRI' else models[0]
        d['other']=other.metrics(x,d['solution']['schedule'])['worst']
        design[kind]=d
    return design
