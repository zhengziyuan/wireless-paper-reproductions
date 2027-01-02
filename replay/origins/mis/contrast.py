"""Suppression outside a guard sector. All opponents remain in the denominator scan."""
from scipy.optimize import minimize
import numpy as np
from aperture import Array,need,pack,unpack,steering,rays,squared
from sensing import targets,chirp,envelope,DECLARED,PITCH

EPS=1.e-12
MUS=tuple(10./(1<<i)for i in range(14))
SCENE=dict(ms1=[20,20],ms2=[16,16],Kphi=3,Ktheta=3,power_dbm=30)


def grid(L):
    az=np.linspace(0.,90.,L)
    el=np.linspace(30.,70.,L)
    return np.column_stack((np.tile(az,L),np.repeat(el,L)))


class Lattice(Array):
    def __init__(self,lines=60):
        xy=targets(SCENE)
        super().__init__([20,20],[16,16],steering([20,20],rays(*xy.T),PITCH,False))
        self.lines=lines
        self.scan=np.vstack((xy,grid(lines)))
        self.pattern=steering([20,20],rays(*self.scan.T),PITCH,False)
        self.outside=np.any(abs(self.scan[None,:,:]-xy[:,None,:])>[22.5,10.],axis=-1)
        self.outside[:,:9]=~np.eye(9,dtype=bool)
        self.masks=[np.flatnonzero(q)for q in self.outside]
        if lines==60:
            need(list(map(len,self.masks))==[3383,3158,3383,3158,2708,3158,3383,3158,3383],'opponents')

    def all(self,x):
        w=self.full(*self.angles(x))
        return DECLARED*squared(self.pattern@w.T)**2

    def score(self,x,mu=None):
        echoes=self.all(x)
        hard=[];soft=[];rivals=[]
        for j,ids in enumerate(self.masks):
            denom=echoes[ids]+EPS
            arg=np.argmax(denom,axis=0)
            q=echoes[j]/denom[arg,np.arange(self.offsets)]
            hard.append(q)
            rivals.append(ids[arg])
            if mu is not None:
                ratios=echoes[j]/denom
                soft.append(q-mu*np.log(np.exp((q-ratios)/mu).sum(axis=0)))
        return np.array(hard),np.array(rivals),np.array(soft)

    def smooth_ratios(self,x,ids,mu):
        """Return the nine soft ratios and their tangent derivatives."""
        phi,theta=self.angles(x)
        W=np.tile(phi,(9,1))
        ix=self.idx[ids]
        W[self.target[:,None],ix]*=theta
        F=self.pattern@W.T
        P=squared(F)
        S=DECLARED*P*P
        B=np.zeros_like(S)
        f=np.empty(9)
        for k,mask in enumerate(self.masks):
            denom=S[mask,k]+EPS
            r=S[k,k]/denom
            low=r.min()
            w=np.exp((low-r)/mu)
            c=w.sum()
            f[k]=low-mu*np.log(c)
            w/=c*denom
            B[mask,k]=-w*r
            B[k,k]=w.sum()
        # The first and second angles both enter an overlapped cell.
        d=-4*DECLARED*np.imag(((B*P*F.conj()).T@self.pattern)*W)
        return f,np.column_stack((d,d[self.target[:,None],ix]))

    def check(self,x):
        hard,other,soft=self.score(x,.625)
        ids=soft.argmax(axis=1)
        f,J=self.smooth_ratios(x,ids,.625)
        need(max(abs(f-soft.max(axis=1)))<1.e-9 and np.all(hard>=soft-1.e-10),'schedule audit')
        err=0.
        for mu in (10.,.625,MUS[-1]):
            f,J=self.smooth_ratios(x,ids,mu)
            for j in range(3):
                v=np.sin(np.arange(self.size)*(.32+j)+j)
                v/=np.linalg.norm(v);eps=1.e-5
                a,b=[self.smooth_ratios(x+s*eps*v,ids,mu)[0]for s in (-1,1)]
                err=max(err,float(np.max(abs((b-a)/(2*eps)-J@v)/np.maximum(1.,abs(J@v)))))
        need(err<2.e-5,'angle derivative check')
        return err

    def view(self,x,ids=None):
        hard,rival,soft=self.score(x,MUS[-1])
        if ids is None:ids=hard.argmax(axis=1)
        rows=self.target,ids
        selected=hard[rows]
        q=rival[rows]
        echo=self.all(x)
        ratios=echo[rows]/(echo[q,ids]+EPS)
        low=soft[rows]
        need(max(abs(ratios-selected))<1.e-9 and min(selected-low)>-1.e-8 and
             max(selected-low-MUS[-1]*np.log(self.outside.sum(axis=1)))<1.e-9,'hard and soft')
        desired=echo[rows]
        return dict(grid=self.lines,slots=ids.tolist(),min_ratio=float(min(selected)),
                    min_db=float(10.*np.log10(min(selected))),ratio=selected.tolist(),soft=low.tolist(),
                    strongest=q.tolist(),rival_angles=self.scan[q].tolist(),desired=desired.tolist(),
                    off_axis=(echo[q,ids]).tolist(),target_power=echo[:9,ids].T.tolist())


def polish(model,x,inner=70,cycles=2):
    """One continuation path. Keep the best hard solution at every stage."""
    seed=model.view(x)
    best=seed['min_ratio'];winner=x.copy();source=-1
    dual=np.zeros(9)
    trace=[]
    for stage,mu in enumerate(MUS):
        # Exact conditional placement before each continuous optimization.
        # This update never forces a continuous placement to be rounded.
        rho=min(3000.,1./mu)
        for cycle in range(cycles):
            _,_,s=model.score(x,mu)
            ids=np.argmax(s,axis=1)
            def fun(a):
                f,J=model.smooth_ratios(a,ids,mu)
                value,w,_=envelope(f,dual,rho)
                return value,-w@J
            cost=fun(x)[0]
            r=minimize(fun,x,jac=True,method='L-BFGS-B',options=dict(
                maxiter=inner,gtol=1.e-7,ftol=1.e-13,maxls=30,maxcor=14))
            if fun(r.x)[0]<=cost+1.e-12:x=r.x
            f,J=model.smooth_ratios(x,ids,mu)
            _,w,eta=envelope(f,dual,rho)
            err=float(np.max(abs(w-dual))/rho)
            norm=float(np.linalg.norm(w@J))
            hard,rival,soft=model.score(x,mu)
            val=float(hard.max(axis=1).min())
            need(val+1.e-9>=min(f),'achievable lower bound')
            trace.append(dict(mu=mu,rho=rho,iterations=int(r.nit),calls=int(r.nfev),status=int(r.status),
                eta=eta,violation=float(max(0.,eta-min(f))),gradient=norm,complementarity=err,
                soft=float(min(f)),hard=val,offset_changes=int(sum(soft.argmax(axis=1)!=ids))))
            dual=w
            if val>best:
                best=val;winner=x.copy();source=len(trace)-1
            if err<1.e-6 and norm<=1.e-5 and trace[-1]['offset_changes']==0:break
    first,second=model.angles(winner)
    q=model.view(winner)
    need(abs(q['min_ratio']-best)<1.e-8,'phase selection')
    tail=trace[-1]
    return dict(initial=seed,steps=trace,winner=source,point=q,phi=pack(first),theta=pack(second),
         final_stop=bool(tail['complementarity']<=1.e-6 and tail['gradient']<=1.e-5 and
                         tail['offset_changes']==0))


def starting(code,root=None):
    from aperture import SENSE,read
    root=SENSE if root is None else root
    if code=='analytic':
        return chirp(SCENE)
    if code.startswith('sinr-'):
        data=read(root.parent/'mis-sensing-fig3-20261229'/'selections.json')
        v=data['states'][code[5:]]['state']
        def vector(name):
            return np.array(v[name]['real'])+1j*np.array(v[name]['imag'])
        return np.angle(np.r_[vector('phi'),vector('theta')])
    if code.startswith('seed-'):
        i=int(code[5:])
        need(0<=i<6000,'start number')
        seed=241219071
        modulus=2147483647
        v=seed*pow(16807,(656+225)*i+225,modulus)%modulus
        z=[]
        for j in range(656):
            v=v*16807%modulus
            z.append(v/modulus)
        return 2.*np.pi*np.array(z)
    raise ValueError('start specification')


def trial(code,root=None,inner=70,cycles=2):
    m=Lattice()
    x=starting(code,root)
    test=m.check(x)
    r=polish(m,x,inner,cycles)
    best=np.angle(np.r_[unpack(r['phi']),unpack(r['theta'])])
    ids=np.asarray(r['point']['slots'])
    fine=Lattice(121).view(best,ids)
    need(max(abs(np.array(fine['desired'])-r['point']['desired']))<1.e-8,'hold schedule on denser grid')
    _,_,soft=m.score(best,MUS[-1])
    sel=np.argmax(soft,axis=1)
    f,J=m.smooth_ratios(best,sel,MUS[-1])
    from maximin import dual
    w=dual(J@J.T,(f-f.min())/max(1.,abs(min(f))))
    residual=float(np.linalg.norm(w@J));slack=float(w@(f-min(f)))
    q=dict(offsets=sel.tolist(),minimum=float(min(f)),gradient=residual,weights=w.tolist(),
           slack=slack,passed=bool(residual<=1.e-5 and slack<=1.e-6))
    return dict(code=code,inner=inner,cycles=cycles,gradient_check=test,dense=fine,
                selected_test=q,**r)


if __name__=='__main__':
    import argparse,json
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--start',default='seed-1670')
    p.add_argument('--inner',type=int,default=70)
    p.add_argument('--cycles',type=int,default=2)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    q=trial(a.start,inner=a.inner,cycles=a.cycles)
    print(q['code'],q['point']['min_db'],q['dense']['min_db'],q['selected_test']['gradient'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
