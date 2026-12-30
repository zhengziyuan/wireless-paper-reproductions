"""RIS sweep with one independent phase vector per target, Figures 15 and 16."""
from ris_support import *
from itertools import product


def directions(k):
    need(1<=k<=6,'target count')
    az=np.linspace(0.,90.,k) if k>1 else np.array([45.])
    u=np.sin(np.deg2rad(50.))*np.stack([np.cos(np.deg2rad(az)),np.sin(np.deg2rad(az))],1)
    return np.exp(2j*np.pi/3*(u@np.indices((10,10)).reshape(2,-1)))


def search(a,p,bits):
    value=-np.inf;ub=np.inf
    w=np.zeros(len(a)-1,complex)
    for i in range(240):
        limit,v=envelope(a,p,bits,w)
        z=a@v
        score=float(gain(z,p))
        if score>value:value=score;phase=v.copy()
        if limit<ub:ub=limit;weight=w.copy()
        if ub/value<1.+7.e-10:break
        factor=min(.5,12./(i+1))
        w+=factor*(match(z,p)-w)
    return dict(phase=encode(phase),weights=encode(weight),value=value,limit=ub,trials=i+1)


def read_weights(v):
    a=np.asarray(v)
    return decode(a.reshape(-1,2))


def evaluate(a,p,bits,item):
    v=decode(item['phase'])
    w=read_weights(item['weights'])
    need(len(v)==100 and len(w)==len(a)-1 and np.isfinite(w).all(),'dimensions')
    need(np.max(abs(abs(v)-1.))<1e-11 and (not bits or np.max(abs(v**(1<<bits)-1))<1e-10),'alphabet')
    x=float(gain(a@v,p))
    y,_=envelope(a,p,bits,w)
    need(0<x<=y<=p*100**4*(1+1e-8),'bounds')
    need(max(abs(x-item['value']),abs(y-item['limit']))<1e-9,'identity')
    need(1<=item['trials']<=240,'search count')
    return x,y


def lines():
    records=[]
    for k in range(1,7):
        u=directions(k)
        for j in range(k):
            a=u[[j]+[l for l in range(k)if l!=j]]
            for bits in LABELS:
                records.append(dict(count=k,target=j,bits=bits,**search(a,alpha(30),bits)))
    return records


def summary(power,counts,readings):
    need(len(power)==72 and len(counts)==63,'regimes')
    p={(v['dbm'],v['target'],v['bits']):v for v in power}
    s={(v['count'],v['target'],v['bits']):v for v in counts}
    ref={q['label']:q for q in readings['points']}
    need(len(p)==72 and len(s)==63 and all(ref[t]['x']==list(POWER)for t in LABELS.values()),'distinct keys')
    rows=[]
    for panel,xs,library in [(15,POWER,p),(16,range(1,7),s)]:
        for bits,label in LABELS.items():
            for i,x in enumerate(xs):
                base=steering()if panel==15 else directions(x)
                n=len(base)
                scale=alpha(x if panel==15 else 30)
                values=[]
                for k in range(n):
                    a=base[[k]+[t for t in range(n)if t!=k]]
                    r=library[x,k,bits]
                    lo,hi=evaluate(a,scale,bits,r)
                    step=2*np.pi/(1<<bits)
                    v=decode(library[x,k,0]['phase'])
                    if bits:v=np.exp(1j*step*np.floor(np.angle(v)/step+.5))
                    q=float(gain(a@v,scale))
                    need(q<=hi+1e-9,'direct rounding')
                    values.append((lo,hi,q))
                low,high,raw=10*np.log10(np.amin(values,axis=0))
                row=dict(figure=panel,x=x,label=label,lower_db=float(low),upper_db=float(high),
                         interval_db=float(high-low),direct_rounding_db=float(raw))
                if panel==15:
                    obs=ref[label]['y'][i]
                    row.update(printed=obs,excess_db=float(obs-high))
                rows.append(row)
    return rows
