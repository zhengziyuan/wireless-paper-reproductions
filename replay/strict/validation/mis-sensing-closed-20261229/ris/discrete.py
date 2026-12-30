"""Exhaustive verification of quantized worst-target limits by angular sectors."""
from target_counts import *


def phase_candidates(c,bits,floor,*,margin=1e-8):
    """Cover every alphabet word with |c @ v| at least floor, up to a common rotation."""
    n=len(c)
    q=1<<bits
    h=2*np.pi/q
    phase=np.angle(c)
    events=np.unique(np.r_[0.,(phase+.5*h)%h,h])
    roots=np.exp(1j*h*np.arange(q))
    for x,y in zip(events[:-1],events[1:],strict=True):
        centre=(x+y)/2
        nearest=(np.floor((centre-phase)/h+.5).astype(int)%q)
        base=c*roots[nearest]
        z=base.sum()*np.exp(-1j*centre)
        arc=(y-x)/2
        peak=abs(z) if abs(np.angle(z))<=arc else z.real*np.cos(arc)+abs(z.imag)*np.sin(arc)
        slack=peak-floor+margin
        if slack<0:continue
        diff=base[:,None]-c[:,None]*roots[None,:]
        loss=np.minimum((diff*np.exp(-1j*x)).real,(diff*np.exp(-1j*y)).real)
        need(loss.min()>-1e-10,'direction interval')
        loss=np.maximum(loss,0.)
        feasible=loss<=slack
        pick=np.flatnonzero(feasible.sum(axis=1)>1)
        def visit(i,left):
            if i==len(pick):
                yield nearest.copy()
                return
            at=pick[i];orig=nearest[at]
            for v in np.flatnonzero(loss[at]<=left):
                nearest[at]=v
                yield from visit(i+1,left-loss[at,v])
            nearest[at]=orig
        yield from visit(0,slack)


def finish(a,p,bits,record):
    need(bits in (1,2),'quantized alphabet')
    val,top=evaluate(a,p,bits,record)
    w=read_weights(record['weights'])
    want=(val/p)**(1./3.)-p**(-1./3.)*(abs(w)**(4./3.)).sum()
    need(want>0,'nontrivial threshold')
    floor=want**.75
    c=a[0]-w@a[1:]
    best=-1.;total=0
    root=np.exp((2j*np.pi/(1<<bits))*np.arange(1<<bits))
    for choice in phase_candidates(c,bits,floor):
        total+=1
        trial=float(gain(a@root[choice],p))
        if trial>best:best=trial;point=choice.copy()
    need(total>0 and best>=val-1e-10 and best<=top+1e-10,'complete discrete interval')
    return dict(phase=point.tolist(),visits=total,limit=float(top),value=best,threshold=float(floor))


def all_cases(power,counts):
    rows=[]
    for f,items in [(15,power),(16,counts)]:
        for r in items:
            bits=r['bits'];k=r['target']
            if not bits:continue
            x=r['dbm'] if f==15 else r['count']
            base=steering()if f==15 else directions(x)
            a=base[[k]+[j for j in range(len(base))if k!=j]]
            p=alpha(x if f==15 else 30)
            rows.append(dict(figure=f,x=x,target=k,bits=bits,**finish(a,p,bits,r)))
    need(len(rows)==90,'discrete cases')
    return rows
