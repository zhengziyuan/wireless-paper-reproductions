"""Recover the phase heuristic, then test a symmetric conditional expectation.

Use identical initial phases and the same fixed number of quadratic-transform
updates. Keep the three scores separate from the archived observations.
"""
import itertools
from scipy.optimize import minimize
from phase_polynomial import GAIN,LATER,Polynomial,form
from paired_ao import (np,json,Path,ROOT,argparse,need,initial_angles,initialization,
                     Surrogate,protection,values,moment,physical,pairs,check)
from optimize import criterion,projection,model,data

CASES=[(u,db)for db in (0,10,20)for u in range(1,7)]
LENGTH=(30,30,40,40,50,50)
GROUPS=('indexed','complete','conditional')
STORAGE=ROOT/'staged'


def history_length(u,db):
    if db==0:return LENGTH[u-1]
    if u==4:return 40
    if u==6 and db==20:return 40
    return 30


def tags(u):
    # The full pair list has no effect with one or two users.
    return (('indexed','conditional')if u<=2 else
           (*GROUPS,'alternative')if u==5 else GROUPS)


def costs(scene,db,balanced=False):
    u=scene['U']
    # U(U-1)/2 pairs replace U-1. Multiplying the desired coefficient
    # by U/2 preserves the relative weight of a pair average.
    if balanced:need(u>=3,'changed pair count')
    alpha=GAIN[u-1]*(u/2 if balanced else 1)
    x=physical(scene,db,reflected=.04)
    f=form(x,u)
    indexed=Polynomial(f,alpha)
    z=dict(indexed=indexed.objective)
    if u>2:
        m=form(x,u,itertools.combinations(range(u),2))
        z['complete']=Polynomial(m,alpha).objective
    # Conditional Gaussian expectation and exact projector average. Keep
    # the legacy tradeoff weight here to study the change in pair terms.
    a=model(scene,db)
    args=data(a)
    projected=alpha*projection(a)
    def corrected(theta):
        p=np.exp(-1j*theta)
        v,g=criterion(args,p,projected)
        return -float(v),(p.conj()*g).imag
    z['conditional']=corrected
    if balanced:return {name:z[name]for name in ('complete','conditional')}
    if u==5:z['alternative']=Polynomial(f,LATER[u-1]).objective
    return z


def solve(cost,a):
    f,g=cost(a)
    scale=max(abs(f),np.linalg.norm(g),1.)
    def fg(theta):
        y,h=cost(theta)
        return y/scale,h/scale
    z=minimize(fg,a,jac=True,method='L-BFGS-B',options=dict(
        maxiter=20000,maxls=35,ftol=1.e-15,gtol=1.e-9,maxcor=15))
    loss,grad=cost(z.x)
    norm=float(np.linalg.norm(grad))
    need(loss<=f+1.e-7*scale,'phase descent')
    return -z.x,dict(status=int(z.status),iterations=int(z.nit),phase_calls=int(z.nfev),cost=loss,
        initial=f,scale=float(scale),gradient=norm,residual=norm/scale,phase_pass=bool(norm<=1.e-6*scale))


def beam(x,u,a,steps,keep):
    W=initialization(x,u)
    R=moment(x,u,a)
    hint=None
    d=[];summary=[]
    for i in range(steps):
        W,q,hint=Surrogate(x,R,W).step(hint)
        val=values(pairs(W,R,16-u))
        need(not d or val[1]>=d[-1][1]-1.e-7,'fixed-phase ascent')
        d.append(val)
        summary.append(q)
        if i+1==keep:
            selected=W.copy()
            guard=protection(x,selected,u)
    need(len(d)>=keep>=1,'retained budget')
    sir,rate=d[keep-1]
    z=dict(record=[round(t[0],9)for t in d],noise=[round(t[1],9)for t in d],
           terminal=sir,unit=rate,protected=guard,
           max_primal=max(t['primal']for t in summary),max_gap=max(abs(t['gap'])for t in summary),
           max_residual=max(t['residual']for t in summary),
           active_calls=sum(t['calls']for t in summary),totals=max(t['totals']for t in summary))
    return selected,z


def experiment(scene,db,count=50,balanced=False):
    u=scene['U']
    x=physical(scene,db,reflected=.04)
    f=costs(scene,db,balanced)
    keep=history_length(u,db)
    length=LENGTH[u-1]
    out={}
    for mode,cost in f.items():
        rows=[]
        best=-np.inf
        for i in range(count):
            _,a=initial_angles(db,u,i,1)
            p,z=solve(cost,-a[0])
            W,q=beam(x,u,p,length,keep)
            rows.append(dict(seed=i,**z,**q))
            if q['terminal']>best:
                best=q['terminal']
                picked=dict(seed=i,angles=p.tolist(),beam=dict(real=W.real.tolist(),imag=W.imag.tolist()))
        out[mode]=dict(trials=rows,winner=picked)
    params=dict(balance=u/2)if balanced else {}
    return dict(U=u,db=db,keep=keep,length=length,designs=out,**params)


def validate(scene,report,num=50):
    u,db=report['U'],report['db']
    need(u==scene['U'] and (u,db) in CASES,'layout')
    x=physical(scene,db,reflected=.04)
    balanced='balance'in report
    if balanced:need(report['balance']==u/2,'pair coefficient')
    f=costs(scene,db,balanced)
    n=history_length(u,db)
    need(tuple(f)==(('complete','conditional')if balanced else tags(u)) and set(f)==set(report['designs']),'methods')
    need((n,report['length'])==(report['keep'],LENGTH[u-1]),'stored columns')
    for name,z in report['designs'].items():
        rows=z['trials'];win=z['winner']
        need(len(rows)==num and [r['seed']for r in rows]==list(range(num)),'starts')
        for r in rows:
            need(len(r['record'])==len(r['noise'])==report['length'],'columns')
            need(abs(r['record'][n-1]-r['terminal'])<1.e-8 and abs(r['noise'][n-1]-r['unit'])<1.e-8,'terminal')
            need(min(np.diff(r['noise']))>=-1.e-7 and r['max_primal']<1.e-6 and r['max_gap']<1.e-6,'steps')
            need(r['phase_pass']==(r['residual']<=1.e-6) and r['iterations']<=20000,'phase')
        r=max(rows,key=lambda t:t['terminal'])
        need(win['seed']==r['seed'],'selected run')
        W=np.array(win['beam']['real'])+1j*np.array(win['beam']['imag'])
        a=np.array(win['angles'])
        check(x,u,W)
        v=values(pairs(W,moment(x,u,a),16-u))
        loss,g=f[name](-a)
        need(max(abs(v[0]-r['terminal']),abs(v[1]-r['unit']),abs(protection(x,W,u)-r['protected']))<1.e-7,'states')
        need(abs(loss-r['cost'])/r['scale']<1.e-7 and
             abs(np.linalg.norm(g)/r['scale']-r['residual'])<1.e-6,'phase check')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=int,choices=range(18),default=12)
    p.add_argument('--starts',type=int,choices=range(1,51),default=50)
    p.add_argument('--balanced',action='store_true',help='hold the weight of a pair average constant for U >= 3')
    p.add_argument('--output',type=Path)
    opt=p.parse_args()
    u,db=CASES[opt.case]
    scene=json.loads((ROOT/'scenes.json').read_bytes())[u-1]
    z=experiment(scene,db,opt.starts,opt.balanced)
    validate(scene,z,opt.starts)
    if opt.output:
        with opt.output.open('x',encoding='utf8')as f:json.dump(z,f,allow_nan=False)
    for name,q in z['designs'].items():
        i=q['winner']['seed']
        print(name,i,q['trials'][i]['terminal'],q['trials'][i]['unit'])
