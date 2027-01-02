"""Power-reoptimized derivatives for a regular active set of either MR policy."""
from dataclasses import dataclass
import numpy as np
from search import Point, maximum, need, price
from power import Problem

# These thresholds identify a locally stable active set. They do not hide
# power or feasibility violations in accepted controls.
ACTIVE = 1.e-7
H = 2.e-4
MARGIN = 5.e-12
TARGET = 2.e-10


class Irregular(ValueError):
    """No derivative claim if the assumed power face is ill conditioned or changes."""


def regular(ok,reason):
    if not ok:
        raise Irregular(reason)


@dataclass
class Summary:
    solves: int = 0
    max_condition: float = 0.
    min_power: float = 1.e30
    min_price: float = 1.e30
    min_cost_slack: float = 1.e30
    min_stream_slack: float = 1.e30
    max_gap: float = 0.


class Face:
    def __init__(self,p):
        need(not p.ap,'matching directions only')
        mr=p.x.mr(p.fast)
        self.start=p
        self.ch=p.x.ch
        self.theta=p.x.phase
        # Scale the stream powers to watts. At the perturbed angle the
        # conversion back to the MR multiplier uses the new direction norm.
        w=(mr.power*p.sol['v']).ravel()
        self.S=np.flatnonzero(w>ACTIVE)
        self.R=np.flatnonzero(p.sol['rho']>ACTIVE)
        self.inactive_w=np.flatnonzero(w<=ACTIVE)
        self.inactive_c=np.flatnonzero(p.sol['rho']<=ACTIVE)
        self.w=w[self.S]
        self.xi=p.g/(1.+p.g)
        regular(len(self.S)+1==self.ch.u+len(self.R),'nonsquare power equations')
        self.stats=Summary()

    def evaluate(self,delta):
        """Resolve both power and dual prices. Verify all inactive inequalities."""
        x=self.ch.moments(self.theta*np.exp(1j*delta.reshape(self.theta.shape)))
        mr=x.mr(self.start.fast)
        f=Problem(x,mr).fixed
        A=f.signal[self.S]
        T=f.total[self.S]
        C=f.cost[np.ix_(self.S,self.R)]
        xi,w=self.xi,self.w.copy()
        for step in range(7):
            F=A-xi*T
            r=np.r_[F.T@w-xi,C.T@w-1.]
            # Solve the Newton system for the common SINR fraction and watts.
            J=np.zeros((len(r),len(r)))
            J[:-len(self.R),:-1]=F.T
            J[:-len(self.R),-1]=-1.-T.T@w
            J[-len(self.R):,:-1]=C.T
            if maximum(r)<8.e-15:
                break
            update=np.linalg.solve(J,-r)
            w+=update[:-1]
            xi+=update[-1]
        regular(maximum(r)<2.e-11 and 0.<xi<1. and min(w)>1.e-9,'primal regularity')
        K=np.zeros_like(J)
        K[:-1]=np.column_stack([F,-xi*C])
        K[-1,:self.ch.u]=1.
        v=np.linalg.solve(K,np.r_[np.zeros(len(self.S)),1.])
        t=v[:self.ch.u]
        rho=np.zeros(1+self.ch.j)
        rho[self.R]=v[self.ch.u:]
        regular(min(v)>1.e-10 and abs(sum(rho)-1.)<2.e-9,'dual regularity')
        t=t/sum(t)
        rho=rho/sum(rho)
        watts=np.zeros(len(f.signal))
        watts[self.S]=w
        cost=f.cost.T@watts
        frac=f.fractions(t,rho)[0]
        slack=min(1.-cost[self.inactive_c],default=1.)
        spare=min(xi-frac[self.inactive_w],default=1.)
        regular(slack>1.e-10 and spare>1.e-10 and max(cost)<1.+1.e-10,
                'face switch')
        condition=max(float(np.linalg.cond(J)),float(np.linalg.cond(K)))
        regular(np.isfinite(condition) and condition<1.e11,'ill-conditioned active face')
        # Use actual achieved SINR as the lower endpoint; never count a
        # numerical resource overrun as an objective improvement.
        amp=watts.reshape(mr.power.shape)/mr.power
        s,d,power,gt=mr.metrics(amp)
        factor=max(1.,max(power)/self.ch.cfg.power,gt/self.ch.cfg.limit)
        if factor>1.:
            amp/=factor*(1.+4.e-15)
            s,d,power,gt=mr.metrics(amp)
        sinr=s/d
        objective=float(min(sinr))
        upper=float(max(frac)/(1.-max(frac)))
        gap=(upper-objective)/max(1.,upper)
        regular(-1.e-10<=gap<=1.e-9 and maximum(sinr-xi/(1.-xi))<1.e-8
                and maximum(frac[self.S]-xi)<1.e-10,'closed primal-dual interval')
        row=self.stats
        row.solves+=1
        row.max_condition=max(row.max_condition,condition)
        row.min_power=min(row.min_power,float(min(w)))
        row.min_price=min(row.min_price,float(min(v)))
        row.min_cost_slack=min(row.min_cost_slack,float(slack))
        row.min_stream_slack=min(row.min_stream_slack,float(spare))
        row.max_gap=max(row.max_gap,abs(gap))
        sol=dict(v=amp,t=t,rho=rho,value=objective,upper=upper,gap=gap,sinr=sinr,
                 power=power,gt=float(gt),certified=True)
        return Point(x,self.start.method,sol)

    def symmetric(self,direction,h):
        a,b=(self.evaluate(sign*h*direction) for sign in (-1.,1.))
        return (b.grad-a.grad).ravel()/(2.*h),a.g,b.g

    def matrix(self,h):
        n=self.theta.size
        out=np.empty((n,n))
        unit=np.zeros(n)
        for j in range(n):
            unit[j]=1.
            out[:,j]=self.symmetric(unit,h)[0]
            unit[j]=0.
        return out


def one(p,h=H,*,verify_only=False):
    """Calculate a reduced Hessian and take a small step if it is safe."""
    face=Face(p)
    n=p.x.phase.size
    zero=face.evaluate(np.zeros(n))
    error=abs(zero.g-p.g)
    gerr=maximum(zero.grad-p.grad)
    regular(error<1.e-7 and gerr<1.e-7,'unperturbed replay')
    coarse=face.matrix(h)
    fine=face.matrix(h*.5)
    est=(4.*fine-coarse)/3.
    skew=maximum(est-est.T)
    Hs=(est+est.T)*.5
    eig=np.linalg.eigvalsh(Hs)
    # A separate direction is repriced by the general power solver.
    direction=np.sin(np.arange(n)+.25)
    direction/=np.linalg.norm(direction)
    real_direction=direction.reshape(p.x.phase.shape)
    ds=5.e-4
    pair=[price(face.ch,p.method,p.x.phase*np.exp(1j*sign*ds*real_direction),
                p.sol,True) for sign in (-1,1)]
    gd=(pair[1].grad-pair[0].grad).ravel()/(2*ds)
    check=maximum(gd-Hs@direction)
    score_d2=(pair[1].g+pair[0].g-2.*zero.g)/(ds*ds)
    prediction=float(direction@Hs@direction)
    change=maximum(fine-coarse)
    row=dict(coordinates=n,streams=face.S.tolist(),resources=face.R.tolist(),
             step=h,initial=float(zero.g),recovered_error=error,recovered_gradient=gerr,
             max_asymmetry=skew,coarse_fine=change,
             largest_eigenvalue=float(eig[-1]),smallest_eigenvalue=float(eig[0]),
             hv_error=check,score_d2=score_d2,predicted_d2=prediction,
             gradient_before=maximum(zero.grad),initial_gap=zero.sol['gap'])
    row['uncertainty']=float(n*(skew+change)+1.e-10)
    row['negative']=bool(eig[-1] < -row['uncertainty'])
    row['positive']=bool(eig[-1] > row['uncertainty'])
    row['mask_match']=bool(all(a.mask==p.mask for a in pair))
    updates=[]
    new=zero
    if not verify_only and eig[-1]<-1.e-11 and skew<1.e-6 and check<1.e-5 and row['mask_match']:
        step=-np.linalg.solve(Hs,zero.grad.ravel())
        delta=maximum(step)
        row['newton_size']=delta
        if delta<.02:
            for j in range(8):
                q=face.evaluate(step/(2**j))
                updates.append([j,float(q.g),maximum(q.grad)])
                if q.g+MARGIN*max(1.,p.g)>=p.g and maximum(q.grad)<maximum(zero.grad):
                    new=q
                    break
    row['updates']=updates
    row['gradient_after']=maximum(new.grad)
    row['regularity']=vars(face.stats)
    return new,row


def polish(p):
    record=[]
    first=p
    for i in range(4):
        try:
            new,audit=one(p)
        except (Irregular,np.linalg.LinAlgError) as exc:
            record.append(dict(error=str(exc)))
            break
        record.append(audit)
        if new.g+MARGIN*max(1.,first.g)<first.g:
            break
        p=new
        if maximum(p.grad)<TARGET or not audit['updates']:
            break
    try:
        _,final=one(p,verify_only=True)
    except (Irregular,np.linalg.LinAlgError) as exc:
        final=dict(error=str(exc))
    general=price(p.x.ch,p.method,p.x.phase,p.sol,True)
    return p,dict(history=record,final_check=final,general_value=general.g,general_gap=general.sol['gap'],
                  general_gradient=maximum(general.grad),same_active=bool(general.mask==p.mask),
                  gradient_error=maximum(general.grad-p.grad))
