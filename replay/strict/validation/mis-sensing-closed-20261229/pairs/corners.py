"""Sensing bounds using a common schedule on up to four extreme targets."""
import itertools
import math
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from analytic import D,cap,read,need,grid,direction


def shape(x):
    m,n=x['ms1'][0],x['ms2'][0]
    k=x['Kphi'] if x['Ktheta']==1 else 0
    need(k or x['Kphi']>1 and x['Ktheta']>1,'corner targets')
    return m,n,k


def groups(pre,settings):
    return sorted(set(shape(x)for x in pre['settings']+settings['points']))


def samples(k):
    if k==0:return np.array([(0,30),(90,30),(0,70),(90,70)],float)
    all_targets=grid(dict(Kphi=k,Ktheta=1))
    return all_targets[np.rint(np.linspace(0,k-1,min(k,4))).astype(int)]


def offsets(m,n):
    a=np.arange(m*m).reshape(m,m)
    return np.lib.stride_tricks.sliding_window_view(a,(n,n)).reshape(-1,n*n)


def paths(m,a,b):
    successor=np.full(m*m,-1)
    start=np.ones(m*m,bool)
    if not np.array_equal(a,b):
        successor[a]=b
        start[b]=False
    labels=np.full(m*m,-1)
    for j,h in enumerate(np.flatnonzero(start)):
        while h>=0:
            labels[h]=j
            h=successor[h]
    need(labels.min()>=0,'translation partition')
    return labels


def event_sweep(w,length):
    """Each column in w holds the angular differences on one component."""
    d=(w+np.pi)%(2*np.pi)-np.pi
    z=(np.exp(.5j*d/length)*length).sum(axis=1)
    idx=np.repeat(np.arange(len(length)),length)
    n=length[idx]
    j=np.arange(len(n))-(np.cumsum(length)-length)[idx]
    angle=(np.pi-d[:,idx]+2*np.pi*j)/(2*n)
    order=np.argsort(angle,axis=1)
    a=np.take_along_axis(angle,order,axis=1)
    jump=(-2j*n*np.sin(np.pi/(2*n)))[order]*np.exp(-1j*a)
    coeff=np.cumsum(np.column_stack([z,jump]),axis=1)
    left=np.column_stack([np.zeros(len(z)),a])
    right=np.column_stack([a,np.full(len(z),np.pi)])
    # Real part at a stationary point or an endpoint.
    where=(-np.angle(coeff))%(2*np.pi)
    candidates=np.maximum(np.real(coeff*np.exp(1j*left)),np.real(coeff*np.exp(1j*right)))
    inside=(where>=left)&(where<=right)
    candidates[inside]=abs(coeff[inside])
    return candidates.max(axis=1)


def amplitudes(layout):
    m,n,k=layout
    targets=samples(k)
    u=direction(targets)
    ij=list(itertools.combinations(range(len(u)),2))
    step=2*np.pi*D*np.array([u[b]-u[a] for a,b in ij])
    x,y=np.indices((m,m)).reshape(2,-1)
    windows=offsets(m,n)
    pairs=np.triu_indices(len(windows))
    table=np.zeros((len(ij),len(pairs[0])))
    if ij:
        for j,(a,b)in enumerate(zip(*pairs)):
            q=paths(m,windows[a],windows[b])
            counts=np.bincount(q)
            sums=np.stack([np.bincount(q,weights=t)for t in (x,y)])
            table[:,j]=event_sweep(step@sums,counts)
        need(np.max(table)<=m*m+1.e-9 and np.min(table)>0,'envelope')
    return dict(layout=list(layout),directions=targets.tolist(),pairs=[list(p)for p in ij],
           shifts=len(windows),amplitude=table.tolist())


def threshold(s,edges,level):
    """Return a feasible simultaneous choice of one offset for each target."""
    k=s.shape[0]
    if k==1:return [0]
    e={p:h>=level for p,h in edges.items()}
    if k==2:
        a=np.argwhere(e[0,1])
        return a[0].tolist() if len(a)else None
    for i in range(len(e[0,1])):
        b=np.flatnonzero(e[0,1][i])
        c=np.flatnonzero(e[0,2][i])
        if not (len(b) and len(c)):continue
        ok=e[1,2][np.ix_(b,c)]
        if not ok.any():continue
        if k==3:
            j,l=np.argwhere(ok)[0]
            return [i,int(b[j]),int(c[l])]
        d=np.flatnonzero(e[0,3][i])
        if not len(d):continue
        possible=(e[1,3][np.ix_(b,d)]@e[2,3][np.ix_(c,d)].T)&ok
        if possible.any():
            j,l=np.argwhere(possible)[0]
            j,l=b[j],c[l]
            h=d[e[1,3][j,d]&e[2,3][l,d]][0]
            return [i,int(j),int(l),int(h)]
    return None


def upper(point,table):
    m,n,k=shape(point)
    s=samples(k)
    g=grid(point)
    need(table['layout']==[m,n,k]and table['directions']==s.tolist(),'array identity')
    need(all(abs(g-v).max(axis=1).min()<1e-9 for v in s),'targets contained in grid')
    u=(m-n+1)**2
    total=10**(cap(m,point['power_dbm'])/10)
    shared=math.ceil(len(g)/u)
    prior=1./(1./total+shared-1)
    if len(s)==1:return dict(bound=cap(m,point['power_dbm']),offsets=[0],coherent=cap(m,point['power_dbm']))
    pairs=list(itertools.combinations(range(len(s)),2))
    need(table['shifts']==u and table['pairs']==list(map(list,pairs)),'placement association')
    edges={}
    for label,vec in zip(pairs,table['amplitude'],strict=True):
        q=np.zeros((u,u))
        need(len(vec)==u*(u+1)//2,'triangular order')
        q[np.triu_indices(u)]=vec
        q[np.tril_indices(u,-1)]=q.T[np.tril_indices(u,-1)]
        need(0<q.min()and q.max()<=m*m+1e-8 and np.ptp(q.diagonal())<1.e-8,'power')
        # Use a conservative amplitude margin before testing thresholds.
        p=total*(np.minimum(q+1e-8,m*m)/(m*m))**4
        p[np.diag_indices(u)]=p.diagonal()/(1+p.diagonal())
        edges[label]=p
    high=min(z.max()for z in edges.values())
    choices=np.unique(np.concatenate([v.ravel()for v in edges.values()]))
    lo=0;hi=len(choices)
    while hi-lo>1:
        i=(hi+lo)//2
        if threshold(s,edges,choices[i]) is None:hi=i
        else:lo=i
    level=choices[lo]
    offsets_at=threshold(s,edges,level)
    need(offsets_at is not None and level<=high+1e-10,'necessary conditions')
    need(hi==len(choices)or threshold(s,edges,choices[hi])is None,'next higher level')
    exact=min(v[offsets_at[i],offsets_at[j]]for (i,j),v in edges.items())
    need(exact==level,'capacity witness')
    db=lambda v:float(10*math.log10(v))
    return dict(coherent=db(total),previous=db(prior),pair=db(high),joint=db(level),
                bound=db(min(level,prior)),offsets=offsets_at)


def assessment(tables,pre,settings):
    need([tuple(t['layout'])for t in tables]==groups(pre,settings),'groups')
    grid_table={tuple(t['layout']):t for t in tables}
    def scan(items):
        return [upper(p,grid_table[shape(p)])for p in items]
    first=scan(pre['settings'])
    revisions=scan(settings['points'])
    rows=[]
    for r in pre['rows']:
        t=first[r['key']]
        need(abs(r['bound']['combined_db']-t['previous'])<1.e-8,'prior bound')
        gap=float(r['reading']-t['bound'])
        rows.append(dict(figure=r['figure'],label=r['label'],x=r['x'],key=r['key'],
              previous=r['above'],above=gap>.001,gap=gap))
        need(not r['above'] or rows[-1]['above'],'known exclusion')
    return dict(preprint=first,revised=revisions,readings=rows,
           previously=sum(r['previous']for r in rows),excluded=sum(r['above']for r in rows))

