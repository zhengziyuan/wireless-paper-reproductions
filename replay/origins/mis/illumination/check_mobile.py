"""Independent verification using each entire shifted aperture."""
from check_words import directions,factor,steering,np,math,need,unpack,read,HERE,SENSE,Path,indexed
from itertools import permutations
ROOT=HERE.parent
DB=10./math.log(10.)


def incidence(cmd,sign):
    """Physical first-layer command for a given effective phase vector."""
    phase=np.exp(1j*np.array(cmd))
    need(phase.shape==(164,) and np.isfinite(phase).all(),'hardware phases')
    phase[:100]*=np.exp(-2j*np.pi/3*sign*np.repeat(np.arange(10),10))
    return phase


def array(phase):
    pattern=[]
    inside=[]
    for r in range(3):
        for s in range(3):
            plate=phase[:100].reshape(10,10).copy()
            plate[r:r+8,s:s+8]*=phase[100:].reshape(8,8)
            pattern.append(plate.ravel())
            inside.append(np.arange(100).reshape(10,10)[r:r+8,s:s+8].ravel())
    return np.stack(pattern),np.stack(inside)


def ratios(fields,p):
    echo=p*abs(fields)**4
    return np.stack([echo[j]/(1.+np.delete(echo,j,axis=0).sum(axis=0))for j in range(len(echo))])


def exclusion(A,p):
    if len(A)==1:return None
    top=0.
    for i in range(len(A)):
        for j in range(i):
            singular=np.linalg.svd(A[[i,j]],compute_uv=False)[0]
            top=max(top,math.sqrt(50.)*singular)
    v=p*top**4
    return float(DB*math.log(v/(1.+v)))


def verify_classes(q,f,j):
    """Remove group duplicates by a fresh set-based enumeration."""
    k=len(directions(f,j))
    sites=[(a,b)for a in range(3) for b in range(3)]
    d=directions(f,j)
    idx=[int(np.argmin(np.linalg.norm(d-t[::-1],axis=1)))for t in d]
    need(np.max(abs(d[idx]-d[:,::-1]))<1.e-8,'transposed targets')
    store=[]
    groups={}
    for path in permutations(range(9),k):
        rev=tuple(8-x for x in path)
        alt=tuple(3*sites[path[u]][1]+sites[path[u]][0] for u in idx)
        key=min(path,rev,alt,tuple(8-x for x in alt))
        if key not in groups:
            store.append(key)
            groups[key]=0
        groups[key]+=1
    sizes=list(groups.values())
    need(q['classes']==len(store) and q['total']==sum(sizes) and
         q['sizes']=={str(t):sizes.count(t)for t in set(sizes)},'complete orbit sizes')
    return store


def price(A,V,place,wanted,p):
    # Differentiate each fourth power before differentiating the ratio.
    W=V[place]
    all_cells=np.arange(100).reshape(10,10)
    rows=[]
    for k,t in enumerate(place):
        entry=A*W[k]
        y=entry.sum(1)
        z=p*abs(y)**4
        dz=-4.*p*(abs(y)**2)[:,None]*np.imag(y.conj()[:,None]*entry)
        numerator=dz[k]/z[k]
        denominator=np.delete(dz,k,axis=0).sum(0)/(1.+sum(np.delete(z,k)))
        delta=numerator-denominator
        i,j=divmod(t,3)
        cells=all_cells[i:i+8,j:j+8]
        rows.append(np.r_[delta,delta[cells.ravel()]])
    values=np.log(ratios(A@V.T,p)[np.arange(len(A)),place])
    w=np.array(wanted['multipliers'])
    need(w.shape==(len(A),) and w.min()>=0. and abs(w.sum()-1.)<1.e-8,'user weights')
    w/=w.sum()
    J=np.array(rows)
    g=float(np.linalg.norm(w@J))
    e=float(w@(values-values.min()))
    need(abs(g-wanted['gradient'])<1.e-8 and abs(e-wanted['slack'])<1.e-8,'dual fit')
    need((g<=1.e-5 and e<=1.e-6)==wanted['passed'],'stationary flag')
    return values,J,w,g,e


def nearby(F,p,place,values,J,w,radius=1.e-4):
    """All selected stops may change inside the real angle ball."""
    n=len(F)
    scale=164.
    margin=math.sqrt(scale)*radius
    a=np.maximum(abs(F)-margin,0.)
    b=abs(F)+margin
    lower=p*a**4
    den=np.stack([1.+np.delete(lower,i,axis=0).sum(0) for i in range(n)])
    high=np.log(p*np.minimum(100.,b)**4/den)
    incumbent=values.min()
    keep=(high>=incumbent-1.e-10)
    fixed=keep.sum(1)==1
    need(keep[np.arange(n),place].all(),'nominal admissibility')
    upper=float(high.max(axis=1).min()-incumbent)
    h=w*fixed
    if sum(h)>0:
        h/=sum(h)
        constant=0.
        for i in np.flatnonzero(h):
            s=place[i]
            slope=p*(np.delete(b[:,s],i)**3).sum()/den[i,s]
            constant+=h[i]*(8./a[i,s]+4.*scale/a[i,s]**2+8.*slope+16.*scale*slope**2)
        bound=float(h@(values-incumbent)+radius*np.linalg.norm(h@J)+.5*radius**2*constant)
        upper=min(upper,bound)
    need(upper>=-1.e-10 and np.isfinite(upper),'local cap')
    return int(fixed.sum()),float(upper)+2.e-10


def inspect(f,j,scale,x,wanted):
    p=factor(f,j,scale)
    A=steering(f,j,-1)
    V,_=array(incidence(x,-1))
    F=A@V.T
    error=0.
    for phase in (0,1):
        other=steering(f,j,phase)@array(incidence(x,phase))[0].T
        error=max(error,float(np.max(abs(other-F))))
    need(error<1.e-9,'continuous substitution')
    levels=ratios(F,p)
    floor=DB*np.log(levels.max(axis=1))
    q=wanted['price']
    place=np.array(q['schedule'])
    score=wanted['metrics']
    k=len(F)
    need(place.shape==(k,) and place.dtype.kind in 'iu'and min(place)>=0 and max(place)<9 and
         len(set(place))==k and list(place)==score['schedule'],'scheduled offsets')
    values,J,w,g,e=price(A,V,place,q,p)
    need(max(abs(floor-values*DB))<1.e-7 and max(abs(floor-score['per_target']))<1.e-7
         and abs(min(floor)-score['worst'])<1.e-7,'complete array reconstruction')
    fixed,bound=nearby(F,p,place,values,J,w)
    return dict(level=float(min(floor)),command_error=error,gradient=g,slack=e,
                forced=fixed,local_log=bound,stopped=q['passed'])


def original_bank(folder):
    rows={}
    for key in ['000-042','000-048','000-054','015-000']:
        file=folder/('cases-'+key+'.json')
        for row in read(file):
            key=row['index']
            if key in (3,7,11,15,19,23,86,87,88,89,90,91):
                need(key not in rows,'unique upstream model')
                rows[key]=row
    need(len(rows)==12,'power sweep excerpts')
    return rows


def check(seeds=HERE/'seeds',solutions=HERE/'polish',power=ROOT/'power',config=SENSE):
    settings=indexed(config)
    raw=original_bank(power)
    output=[]
    for index in range(7):
        seed=read(seeds/('seed-%d.json'%index))
        result=read(solutions/('group-%d.json'%index))
        need(seed['group']==index==result['group'],'comparison group')
        f=15 if index==0 else 16
        group=verify_classes(seed['routes'],f,max(index-1,0))
        order=[(t,name) for t in (range(6) if index==0 else [index-1])for name in ['archived','declared']]
        for (j,name),tr,d in zip(order,seed['rows'],result['results'],strict=True):
            cfg=settings[j+6*(f-15)]
            _,_,tag,scene=cfg
            need((tr['name'],tr['point'])==(name,j) and (d['name'],d['point'],d['index'])==(name,j,tag)
                 and raw[tag]['scene']==scene,'mapped hardware settings')
            A=steering(f,j,0)
            p=factor(f,j,name)
            previous=raw[tag]['designs']['archive'if name=='archived'else 'single_PRI']
            v=np.r_[unpack(previous['phi']),unpack(previous['theta'])]
            need(max(abs(abs(v)-1.))<1.e-10 and len(v)==164,'old hardware')
            old=DB*math.log(ratios(A@array(v)[0].T,p).max(1).min())
            need(abs(old-previous['solution']['worst'])<1.e-7 and abs(d['level']-p)<1.e-14,
                'old minimum and units')
            screen=tr['screen']
            winners=tr['winners']
            need(len(group)==screen['count'] and len(winners)==min(16,len(group)),'screen coverage')
            for t in winners:
                s=t['path']
                need(tuple(s)==group[t['representative']],'representative index')
                field=A@array(incidence(t['x'],0))[0].T
                values=ratios(field,p)
                need(abs(math.log(values[np.arange(len(A)),s].min())-t['fixed'])<1.e-8 and
                     abs(math.log(values.max(1).min())-t['flexible'])<1.e-8,'shortlist')
            first=d['first']
            last=d['chosen']
            previous_value=old
            for q in [first,last]:
                metrics=inspect(f,j,name,q['x'],q)
                values=[t['final']for t in q['attempts']]
                need(abs(q['old']-old)<1.e-7 and values[q['pick']]==max(values) and
                     metrics['level']>=max(previous_value,max(values))-1.e-7,'full feasible choice')
                previous_value=metrics['level']
            cap=exclusion(A,p)
            need((cap is None and d['repeated']is None) or
                 (cap is not None and abs(cap-d['repeated'])<1.e-7 and cap<previous_value-1.e-8),
                 'no improving collision')
            output.append(dict(figure=f,point=j,index=tag,scale=name,targets=len(A),eta=p,
                         assignments=seed['routes']['total'],classes=len(group),
                         collision_dB=cap,old_dB=old,screen_dB=screen['final']*DB,
                         refined_dB=first['metrics']['worst'],transfer_dB=d['later_gain'],
                         **metrics))
    return output


if __name__=='__main__':
    rows=check()
    print(len(rows),'mobile designs, maximum field difference',
          max(x['command_error']for x in rows),'maximum local natural-log gain',
          max(x['local_log']for x in rows))
