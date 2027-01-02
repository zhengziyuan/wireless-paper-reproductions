"""Small numerical checks of iteration accounting. No paper ordinates."""
from math import log,exp
from aperture import need


def trace(cap=30):
    start=1.e-3
    floor=1.e-6
    step=(floor/start)**(1./30.)
    epsilon=start
    eligible=[]
    for j in range(1,cap+1):
        previous=epsilon
        if previous<=floor:eligible.append(j)
        epsilon=max(floor,step*previous)
    return dict(start_of_last=previous,end=epsilon,eligible=eligible)


def evaluate():
    # The distance test cannot stop until the old tolerance reaches the floor.
    q=trace()
    need(q['start_of_last']>1.e-6 and not q['eligible'],'before update')
    need(abs(q['start_of_last']-10.**(-5.9))<1.e-16,'outer ordering')
    longer=trace(50)
    need(bool(longer['eligible']),'longer variant')
    # Decreasing residuals would call for a fixed penalty, absent a
    # separate growth rule. The recovered OR makes rounds 2..30 automatic.
    automatic=1.
    conditional=1.
    for j in range(2,31):
        now=.5**j
        old=.5**(j-1)
        if j>1 or now>.8*old:automatic*=1.2
        if now>.8*old:conditional*=1.2
    need(abs(automatic-1.2**29)<1.e-11 and conditional==1.,'growth')
    # Rounded vs feasible scoring on a tiny two-slot example.
    # A raw epigraph variable can exceed the actually attained worst value.
    powers=((1.,2.),(3.,1.))
    allocation=((.6,.4),(.5,.5))
    constrained=[sum(p*x for p,x in zip(v,w))for v,w in zip(powers,allocation)]
    eta=2.2
    violation=max(0.,eta-min(constrained))
    best=min(max(p)for p in powers)
    rounded=min(p[w.index(max(w))]for p,w in zip(powers,allocation))
    need(eta>best>=min(constrained)>rounded and violation>0.,'rounding')
    # A shifted log sum is finite at the final temperature.
    mu=1.e-6
    need(sum(exp(-v/mu)for v in constrained)==0.,'raw exponentials')
    m=min(constrained)
    soft=m-mu*log(sum(exp((m-v)/mu)for v in constrained))
    need(0.<=m-soft<=mu*log(2.),'stable smoothing')
    return dict(short=q,long=longer,automatic=automatic,conditional=conditional,
                illustration=dict(claim=eta,violation=violation,relaxed=m,rounded=rounded,best=best))


if __name__=='__main__':print(evaluate())
