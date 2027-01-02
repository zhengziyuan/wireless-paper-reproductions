"""Keep calibration, discrete checking and robust operation separate."""
from unknown import Design,USERS,advantage,command,unpack,design,np
from mixture import two_points,need,unpack as read_command
from service import enclose,dual_check


def lock_centre(field,curve):
    """Start with a power-minimizing beam pattern for a known pitch."""
    c=curve[0]['c']
    need(curve[0]['r']==0,'nominal')
    V,q=unpack(curve[0]['physical'])
    return [dict(c=c,r=z['r'],margin=advantage(field,c,z['r'],V,q),
                 service=enclose(field,c,z['r'],V,q))for z in curve]


def endpoints_only(field,c,r):
    """Design for just two possible pitches, then check the interval."""
    experiment=two_points(field,c,r)
    b=experiment['ctrl']
    _,q,V=read_command(b)
    phase=[c-r,c+r]
    gap=dual_check(field,phase,experiment['mix'],b)
    lo=experiment['lower']
    trace=enclose(field,c,r,V,q)
    excluded=design(field,c,r,target=True)
    need(excluded['status']=='excluded','required power')
    return dict(c=c,r=r,mix=experiment['mix'].tolist(),price=b,price_slack=gap,
                endpoints=lo,interval=trace,excluded=excluded,
                optim=bool(experiment['ok']),calls=int(experiment['evaluations']))


def penalty_audit(field,c,r):
    m=Design(field,[(i,float(x)) for x in (c-r,c,c+r) for i in range(USERS)])
    b,V,e,h=m.solve()
    p=m.fixed(V)
    primal=None
    if p is not None:
        q=p/p.sum()
        primal=command(V,q,advantage(field,c,r,V,q))
    return dict(c=c,r=r,questions=m.questions.tolist(),weights=b.tolist(),
                gap=float(e.min()),state=primal,history=h)


def tests(field):
    """Central derivative checks in the variables used by both solvers."""
    rng=np.random.default_rng(142)
    from mixture import mean_problem
    z=Design(field,[(i,float(x)) for x in (900,950,1000) for i in range(USERS)])
    b=np.full(len(z.user),1.0e-3)
    mu=.1
    g,H=z.derivatives(z.state(b)[0],b,mu)
    u=rng.uniform(-1.,1.,len(z.user))
    def go(t):
        w=b*(1+t*u)
        L,h=z.state(w)
        return w.sum()+mu*h,z.derivatives(L,w,mu)[0]/(1+t*u)
    a,s=go(-1.e-4)
    d,p=go(1.e-4)
    errors=[float(abs(g@u-(d-a)/2.e-4)),float(np.max(abs(H@u+(p-s)/2.e-4)))]
    m=.5+np.linspace(-.44,.44,15)
    y=rng.normal(size=15)
    x=np.stack([field(900.),field(1000.)])
    def score(m):
        return mean_problem(x,np.column_stack((1-m,m)))
    v,g=score(m)[:2]
    diff=(score(m+1.e-5*y)[0]-score(m-1.e-5*y)[0])/2.e-5
    errors.append(float(abs(diff-y@(g[:,1]-g[:,0]))))
    need(max(errors)<1.e-7,'first and second differences')
    return errors


def controls(field,rows):
    calibrated=[]
    for c in (500,950):
        calibrated.extend(lock_centre(field,[z for z in rows if z['c']==c]))
    pitfalls=[endpoints_only(field,c,r)for c,r in ((500,25),(950,50))]
    diagnostic=[penalty_audit(field,c,r)for c,r in ((500,10),(500,15),(950,40),(950,44))]
    return dict(centre=calibrated,ends=pitfalls,plain=diagnostic,derivatives=tests(field))
