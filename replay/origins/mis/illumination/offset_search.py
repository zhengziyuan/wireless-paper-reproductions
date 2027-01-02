"""MIS counterpart: try every injective stop assignment up to exact symmetries.

Within an assignment the phases remain nonconvex. Angular screening and
refinement give feasible values only. The electronic benchmark is not
used to select schedules, starts, budgets or accepted trial points.
"""
from itertools import permutations
from collections import Counter
from signed_paths import (np,math,need,HERE,ROOT,read,pack,unpack,targets,
                          SENSE,indexed,GAINS,dump,Path)
from sensing import Echo,PITCH
from maximin import improve,stationarity,precondition
from curved import solve as curvature

DB=10./np.log(10.)
KEEP=16
ALIGN=18
GUESS=4
ROUNDS=48
RUNS={'archive':'archived','single_PRI':'declared'}


def layouts(config=SENSE):
    q=indexed(config)
    return [q[:6]]+[[v] for v in q[6:]]


def reflection(scene):
    az_el=targets(scene)
    perm=[]
    for a,t in az_el:
        r,=np.flatnonzero((abs(az_el[:,0]+a-90.)<1.e-8)&(abs(az_el[:,1]-t)<1.e-8))
        perm.append(int(r))
    return np.array(perm)


def representatives(scene):
    k=scene['Kphi']*scene['Ktheta']
    flip=reflection(scene)
    need(scene['ms1']==[10,10] and scene['ms2']==[8,8] and k<=6,'small movable aperture')
    q=np.array(list(permutations(range(9),k)),int)
    r=q[:,flip]
    swap=(r%3)*3+r//3
    def index(a):
        return a@(9**np.arange(k-1,-1,-1))
    choices=np.array([index(a)for a in [q,8-q,swap,8-swap]])
    used=np.min(choices,axis=0)==choices[0]
    count=np.unique(np.min(choices,axis=0),return_counts=True)[1]
    need(len(q)==math.perm(9,k) and used.sum()==len(count) and np.isin(count,[1,2,4]).all(),
         'orbits of the schedule group')
    return q[used],dict(total=len(q),classes=len(count),sizes=dict(Counter(map(str,count))))


def repeated_bound(model):
    """Operator norm for two targets sharing a single position."""
    if model.k==1:
        return None
    cross=abs(model.A@model.A.conj().T)
    ids=np.triu_indices(model.k,1)
    corr=float(cross[ids].max())
    power=model.m*(model.m+corr)*.5
    echo=model.eta*power**2
    return float(10.*np.log10(echo/(1.+echo)))


def row_cells(v,paths):
    return (np.arange(len(paths))[:,None,None],np.arange(v.k)[None,:,None],v.idx[paths])


def batch_vectors(v,x,cells):
    p,t=v.angles(x)
    mask=np.broadcast_to(p[:,None,:],(len(x),v.k,v.m)).copy()
    mask[cells]*=t[:,None,:]
    return mask


def batch_ratio(v,W):
    F=W@v.A.T
    echo=v.eta*abs(F)**4
    main=np.diagonal(echo,axis1=1,axis2=2)
    den=1.+(echo*v.opponents).sum(axis=-1)
    return np.log(np.maximum(main,1.e-300))-np.log(den)


def qstart(v,paths):
    """Fit direction = a + Q*offset with Q symmetric."""
    ss=np.column_stack(np.divmod(paths.ravel(),3)).reshape(len(paths),v.k,2)
    s=np.zeros((len(paths),v.k,2,5))
    s[:,:,0,0]=1.
    s[:,:,1,1]=1.
    s[:,:,0,2:4]=ss
    s[:,:,1,3:5]=ss
    V=2.*np.pi*PITCH*v.direction
    fit=np.linalg.pinv(s.reshape(len(paths),-1,5),rcond=1.e-12)@V.ravel()
    def basis(n):
        r,c=np.indices((n,n)).reshape(2,-1)
        return np.array([r,c,.5*r*r,r*c,.5*c*c])
    return np.column_stack((-fit@basis(10),fit[:,2:]@basis(8)[2:]))


def unit(z):
    return np.divide(z,abs(z),out=np.ones_like(z),where=abs(z)>1.e-13)


def aim(v,x,cells,steps=ALIGN):
    """Alternate the two sheets and the output angles of the desired fields."""
    p,t=v.angles(x)
    nt=len(x)
    expanded=np.broadcast_to(v.A,(nt,v.k,v.m))
    prior=np.zeros(nt)
    for _ in range(steps):
        fixed=expanded.copy()
        fixed[cells]*=t[:,None,:]
        signal=(fixed*p[:,None,:]).sum(-1)
        need((abs(signal).sum(1)>=prior-1.e-7).all(),'nondecreasing sum of amplitudes')
        prior=abs(signal).sum(1)
        c=unit(signal).conj()[:,:,None]
        p=unit((c*fixed).sum(1)).conj()
        fixed=expanded*p[:,None,:]
        foc=fixed[cells]
        t=unit((c*foc).sum(1)).conj()
    return np.angle(np.column_stack((p,t)))


def weighted(v,x,cells,mu):
    """Batched smooth gradients at the specified, distinct target stops."""
    W=batch_vectors(v,x,cells)
    F=W@v.A.T
    w2=F.real**2+F.imag**2
    main=np.diagonal(w2,axis1=1,axis2=2)
    den=1.+v.eta*((w2*w2)*v.opponents).sum(axis=-1)
    f=np.log(np.maximum(v.eta*main**2,1.e-300))-np.log(den)
    low=f.min(1)
    weights=np.exp((low[:,None]-f)/mu)
    weights/=weights.sum(1,keepdims=True)
    alpha=-v.eta*w2*v.opponents/den[:,:,None]
    alpha[:,v.target,v.target]=1./np.maximum(main,1.e-150)
    grad=-4.*np.imag(W*((alpha*F.conj())@v.A))*weights[:,:,None]
    return low,np.column_stack((grad.sum(1),grad[cells].sum(1)))


def screen(v,start,cells):
    x=start.copy()
    best=np.full(len(x),-np.inf)
    first=None
    save=x.copy()
    g=h=0.
    for k in range(ROUNDS):
        # Record the true minimum even while fitting a smooth objective.
        loss=k/(ROUNDS-1)
        value,dx=weighted(v,x,cells,.42*.04**loss)
        if k==0:first=value
        use=value>best
        save[use]=x[use]
        best[use]=value[use]
        g=.85*g+.15*dx
        h=.95*h+.05*dx*dx
        step=.092*(1.-.91*loss)
        x=x+step*math.sqrt(1.-.95**(k+1))/(1.-.85**(k+1))*g/(np.sqrt(h)+1.e-9)
    # The last update deserves the same evaluation as every earlier one.
    value=batch_ratio(v,batch_vectors(v,x,cells)).min(axis=1)
    use=value>best
    save[use]=x[use]
    best[use]=value[use]
    return first,best,save


def models(group,config=SENSE):
    return {(j,name): Echo(s,coefficient)
            for f,j,k,s in layouts(config)[group] for name,coefficient in GAINS.items()}


def choices(group,instances):
    v=next(iter(instances.values()))
    orders,count=representatives(v.scene)
    stream=np.random.default_rng(7331+group)
    pools={key:[]for key in instances}
    scores={key:[]for key in instances}
    best={key:[]for key in instances}
    for first in range(0,len(orders),120):
        routes=orders[first:first+120]
        cells=row_cells(v,routes)
        guesses=[qstart(v,routes)]
        guesses.extend(stream.uniform(-np.pi,np.pi,(GUESS-1,len(routes),v.size)))
        fit=[aim(v,g,cells) for g in guesses]
        measurements=[]
        for x in fit:
            F=batch_vectors(v,x,cells)@v.A.T
            measurements.append(abs(F)**4)
        E=np.array(measurements)
        diag=np.maximum(np.diagonal(E,axis1=2,axis2=3),1.e-300)
        noise=(E*v.opponents).sum(-1)
        fit=np.stack(fit)
        for key,model in instances.items():
            values=(np.log(model.eta*diag)-np.log1p(model.eta*noise)).min(-1)
            take=values.argmax(0)
            x=fit[take,np.arange(len(take))]
            start,value,y=screen(model,x,cells)
            need(max(abs(start-values.max(axis=0)))<1.e-7,'seed minimum')
            scores[key].append(start)
            best[key].append(value)
            for ix in np.argsort(-value,kind='stable')[:KEEP]:
                pools[key].append((float(value[ix]),first+int(ix),routes[ix],y[ix],int(take[ix])))
            pools[key]=sorted(pools[key],key=lambda z:(-z[0],z[1]))[:KEEP]
    info={}
    for key in instances:
        v0,v1=np.concatenate(scores[key]),np.concatenate(best[key])
        info[key]=dict(count=len(v1),initial=float(v0.max()),final=float(v1.max()),
                       below=float(v1.min()),improved=int(np.sum(v1>v0+1.e-7)))
        need(np.all(v1>=v0-1.e-9) and len(v1)==len(orders),'all starts')
    return count,info,pools


def check_symmetry(v,rng):
    perm=reflection(v.scene)
    x=rng.uniform(-np.pi,np.pi,v.size)
    p=x[:100].reshape(10,10)
    t=x[100:].reshape(8,8)
    f=v.fields(*v.angles(x)).reshape(v.k,3,3)
    peak=0.
    for a,b,ref in [(-p[::-1,::-1],-t[::-1,::-1],f[:,::-1,::-1]),
                    (p.T,t.T,f[perm].swapaxes(1,2)),
                    (-p[::-1,::-1].T,-t[::-1,::-1].T,f[perm,::-1,::-1].swapaxes(1,2))]:
        g=v.fields(*v.angles(np.r_[a.ravel(),b.ravel()]))
        peak=max(peak,float(abs(abs(g)-abs(ref).reshape(v.k,9)).max()))
    need(peak<1.e-9,'symmetry of full fields')
    return peak


def tests(config=SENSE):
    rng=np.random.default_rng(53547)
    peaks=np.zeros(3)
    records=[]
    for j in range(7):
        all_models=models(j,config)
        v=next(iter(all_models.values()))
        paths,info=representatives(v.scene)
        records.append(info)
        xx=np.array([rng.uniform(-np.pi,np.pi,v.size)for _ in range(6)])
        ids=paths[rng.integers(0,len(paths),size=6)]
        cells=row_cells(v,ids)
        # Offset the analytic chirp slightly to avoid zero-field log singularities.
        trials=[xx,qstart(v,ids)+.01*xx,aim(v,xx,cells)]
        for v in (list(all_models.values())[0],list(all_models.values())[-1]):
            peaks[0]=max(peaks[0],check_symmetry(v,rng))
            for z in trials:
                mu=.09
                values,direction=weighted(v,z,cells,mu)
                origin=batch_ratio(v,batch_vectors(v,z,cells))
                for x,path,f,b,g in zip(z,ids,origin,values,direction):
                    w,J=v.gradient(x,path)
                    weight=np.exp((w.min()-w)/mu)
                    peaks[1]=max(peaks[1],max(abs(w-f)),abs(b-w.min()),
                                 abs(g-(weight/weight.sum())@J).max())
                    # Check the directional derivative by two function evaluations.
                    d=unit(rng.normal(size=v.size)).real/np.sqrt(v.size)
                    test=[]
                    for step in (-1.e-5,1.e-5):
                        q=v.gradient(x+step*d,path)[0]
                        test.append(-mu*np.logaddexp.reduce(-q/mu))
                    peaks[2]=max(peaks[2],abs((test[1]-test[0])/2.e-5-g@d))
    need(peaks[1]<1.e-7 and peaks[2]<1.e-5,'batched gradient')
    return peaks.tolist(),records


def run(group,config=SENSE):
    array=models(group,config)
    counts,logs,candidates=choices(group,array)
    rows=[]
    for (j,name),model in array.items():
        row=logs[j,name]
        finalists=[]
        for score,slot,path,x,variant in candidates[j,name]:
            metrics=model.metrics(x,path)
            need(abs(score*DB-metrics['worst'])<1.e-7,'shortlist geometry')
            finalists.append(dict(representative=slot,path=path.tolist(),
                             variant=variant,x=x.tolist(),fixed=score,
                             flexible=float(min(model.choose(x)[0]))))
        rows.append(dict(point=j,name=name,level=model.eta,
                  duplicated=repeated_bound(model),screen=row,winners=finalists))
    return dict(group=group,routes=counts,rows=rows)


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path)
    cli.add_argument('--group',type=int,choices=range(7))
    args=cli.parse_args()
    if not args.folder:
        print(tests())
    else:
        args.folder.mkdir(parents=True,exist_ok=True)
        for k in (range(7)if args.group is None else [args.group]):
            z=run(k)
            dump(args.folder/('seed-%d.json'%k),z)
            print(k,z['routes'])
