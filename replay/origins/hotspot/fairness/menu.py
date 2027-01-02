"""Exhaust the six-user groups and a finite menu of surface settings.

The LP handles equal statistical rates within each simultaneous group.
It allows arbitrary time sharing, plus a fixed dead time per phase change.
"""
from balanced import (np,K,U,HERE,scenario,HIGH,P,need,fields,optimum,bracket,
                      slopes,targets,inverse_power,config)
from channel import combine,link
from scipy.optimize import linprog
from pathlib import Path
import argparse,json,csv,io

LABELS=('sum','joint','shared','only1','only2','only3','only4','only5','only6')
ROOT=HERE/'switches'
SUBSETS=np.arange(1,64)
MEMBERS=((SUBSETS[:,None]>>np.arange(6))&1).astype(float)


def library(path):
    q=json.loads(path.read_bytes())
    # The AO sum phase, joint max-min, one phase for all slots, and
    # six phases individually optimized for one hotspot at a time.
    p=np.array([s['slots'][0]['phase']for s in (q[1],q[4],q[7])]+
               [s['phase']for s in q[8]['slots']])
    need(p.shape==(9,25),'phase menu')
    return p


def subset(mask,n):
    return np.flatnonzero((mask>>np.arange(n))&1)


def serial(f,x):
    with f.open('xb')as h:
        h.write((json.dumps(x,allow_nan=False,separators=(',',':'))+'\n').encode())


def generate(angles):
    z,p0=scenario()
    for a,phi in enumerate(angles):
        full=fields(z,np.exp(1j*phi))
        groups=[]
        for group in range(1,64):
            ix=np.r_[np.arange(K),K+subset(group,U)]
            C=full[ix]
            _,_,p,t,_,_,_,_=optimum(C,p0)
            b=bracket(C,p,t)
            groups.append(dict(group=group,p=p.tolist(),target=t,
                               prices=b['prices'],upper=b['upper']))
        yield dict(name=LABELS[a],angle=phi.tolist(),groups=groups)


def beam(full,row):
    group=int(row['group'])
    ix=np.r_[np.arange(K),K+subset(group,U)]
    C=full[ix]
    p=np.array(row['p'])
    need(p.shape==ix.shape and min(p)>0. and abs(p.sum()-P)<1.e-8,'price sum')
    V,G,_,_=slopes(C,p)
    u=inverse_power(G,p)
    W=V*np.sqrt(u)
    X=(W.conj().T@C@W).diagonal(axis1=1,axis2=2).real.copy()
    desired=np.diag(X).copy()
    np.fill_diagonal(X,0.)
    sinr=desired/(1.+X.sum(axis=1))
    need(min(sinr[:K])>HIGH-1.e-8 and abs(np.vdot(W,W)-P)<1.e-8,'downlink')
    need(max(abs(sinr[K:]-row['target']))<1.e-8,'equal within each group')
    y=np.array(row['prices'])
    caps=np.r_[np.full(K,HIGH),np.full(len(p)-K,row['upper'])]
    H=np.eye(16)+(y[:,None,None]*C).sum(0)
    H=H-((1.+1./caps)*y)[:,None,None]*C
    margin=float(np.linalg.eigvalsh((H+H.conj().transpose(0,2,1))*.5).min())
    need(margin>0. and min(y)>0. and y.sum()>P and row['upper']>max(sinr[K:]),
         'upper power certificate')
    return W,ix,float(np.log2(1.+min(sinr[K:]))),float(np.log2(1.+row['upper'])),margin


def program(m,lo,hi):
    a=subset(m,9)
    # For each group only its largest available common rate matters.
    which=a[np.argmax(lo[a],axis=0)]
    speed=np.max(lo[a],axis=0)
    top=np.max(hi[a],axis=0)
    B=MEMBERS*speed[:,None]
    singles=(1<<np.arange(U))-1
    y=1./speed[singles]
    non_single=MEMBERS.sum(axis=1)>1
    factor=float(max((B@y)[non_single]))
    if factor<=1.:
        duration=np.zeros(len(B))
        duration[singles]=y
    else:
        lp=linprog(np.ones(len(B)),A_ub=-B.T,b_ub=-np.ones(U),method='highs-ds')
        need(lp.success,'fractional service cover')
        duration=lp.x
        y=np.maximum(0.,-lp.ineqlin.marginals)
    duration=np.maximum(0.,duration)/np.sum(np.maximum(0.,duration))
    y=y/y.sum()
    positive=np.flatnonzero(duration>0.)
    used=set(which[positive].tolist())
    lower=float(min(duration@B))
    upper=float(max(top*(MEMBERS@y)))
    need(min(y)>=0. and lower<=upper<lower+1.e-5,'paired allocation bounds')
    return dict(mask=m,limit=len(a),used=len(used),lower=lower,upper=upper,
                factor=factor,dual=y.tolist(),slots=[dict(phase=int(which[j]),
                group=int(j+1),duration=float(duration[j]))for j in positive])


def inspect(menu,rows):
    z,p0=scenario()
    need(len(menu)==9 and len(rows)==511,'coverage')
    lo=np.zeros((9,63));hi=lo.copy();bound=1.
    for i,t in enumerate(menu):
        need(t['name']==LABELS[i]and len(t['groups'])==63,'menu rows')
        C=fields(z,np.exp(1j*np.array(t['angle'])))
        for j,b in enumerate(t['groups']):
            need(b['group']==j+1,'group order')
            _,_,v,u,d=beam(C,b)
            lo[i,j],hi[i,j]=v,u
            bound=min(bound,d)
    # Reconstruct the proof with upper bounds for groups and attainable
    # physical rates for singletons. The smaller factor in program()
    # alone only describes the feasible-column LP, not all group beams.
    largest=0.
    singles=(1<<np.arange(U))-1
    mixed=MEMBERS.sum(axis=1)>1
    for m,r in enumerate(rows,1):
        allowed=subset(m,9)
        price=np.array(r['dual'])
        full=np.max(hi[allowed],axis=0)
        solo=np.max(lo[allowed],axis=0)[singles]
        need(min(solo)>0.,'positive solo rates')
        largest=max(largest,float(max(full[mixed]*(MEMBERS[mixed]@(1./solo)))))
        need(m==r['mask']and len(allowed)==r['limit']and price.shape==(6,)and
             min(price)>=0. and abs(price.sum()-1.)<1.e-10,'dual weights')
        t=np.zeros(6)
        time=0.
        active=set()
        for slot in r['slots']:
            a,j,h=slot['phase'],slot['group']-1,slot['duration']
            need(a in allowed and 0<=j<63 and h>0.,'slot')
            time+=h
            t+=h*lo[a,j]*MEMBERS[j]
            active.add(a)
        need(abs(time-1.)<1.e-10 and len(active)==r['used'],'durations')
        u=float(np.max(hi[allowed]*(MEMBERS@price)))
        need(abs(min(t)-r['lower'])<1.e-9 and abs(u-r['upper'])<1.e-9 and
             0.<=u-min(t)<1.e-5,'schedule upper and lower')
    need(0.<largest<1.,'simultaneous group vs time sharing')
    return lo,hi,bound

def summarize(menu,rows):
    lo,hi,margin=inspect(menu,rows)
    z,_=scenario()
    H,G,B,_=link(config(20,U),0,1000)
    table=[]
    for limit in range(1,10):
        choices=[r for r in rows if r['limit']<=limit]
        b=max(choices,key=lambda r:(round(r['lower'],13),-r['used'],-r['mask']))
        cap=max(r['upper']for r in choices)
        frame=np.zeros((1000,U))
        for slot in b['slots']:
            a=slot['phase'];j=slot['group']-1
            phase=np.array(menu[a]['angle'])
            W,ix,*_=beam(fields(z,np.exp(1j*phase)),menu[a]['groups'][j])
            M=combine(H,G,B,np.broadcast_to(phase,(1000,25)))[:,ix,:]
            Y=abs(M@W)**2
            g=Y.diagonal(axis1=1,axis2=2).copy()
            d=np.arange(len(ix));Y[:,d,d]=0.
            r=np.log2(1.+g/(1.+Y.sum(axis=2)))
            frame[:,ix[K:]-K]+=slot['duration']*r[:,K:]
        s=frame.sum(axis=1)
        table.append(dict(limit=limit,mask=b['mask'],used=b['used'],slots=len(b['slots']),
                          lower=b['lower'],upper=cap,user_min=float(min(frame.mean(axis=0))),
                          sum_rate=float(s.mean()),sum_se=float(s.std(ddof=1)/np.sqrt(len(s)))))
    # A frame repeats cyclically. Visiting r>1 configurations in r
    # contiguous blocks costs r changes including the return.
    def cost(k):return k if k>1 else 0
    pack=[]
    for j in range(101):
        delta=j/1000.
        def retained(k):return max(0.,1.-delta*cost(k))
        b=max(table,key=lambda t:t['lower']*retained(t['used']))
        cap=max(t['upper']*retained(t['limit'])for t in table)
        value=b['lower']*retained(b['used'])
        need(value<=cap<value+1.e-5,'switch cost bound')
        pack.append(dict(dead_time=delta,mask=b['mask'],configurations=b['used'],
                         lower=value,upper=cap,retained=retained(b['used'])))
    return table,pack,dict(groups=int(hi.size),subsets=len(rows),min_margin=margin,
             group_gap=float(np.max(hi-lo)),max_non_single=max(t['factor']for t in rows),
             mixed=sum(t['factor']>1. for t in rows),
             lp_gap=max(r['upper']-r['lower'] for r in rows),
             worst_gap=max(r['upper']-r['lower']for r in pack))


def csv_bytes(rows):
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader();w.writerows(rows)
    return f.getvalue().encode()


def build(dest,schedules=HERE/'schedules.json'):
    dest.mkdir(parents=True)
    menu=list(generate(library(schedules)))
    lo,hi=[np.array([[np.log2(1.+s[k])for s in t['groups']]for t in menu]) for k in ('target','upper')]
    rows=[program(m,lo,hi)for m in range(1,512)]
    table,pack,meta=summarize(menu,rows)
    serial(dest/'menu.json',menu)
    serial(dest/'times.json',rows)
    serial(dest/'audit.json',meta)
    for name,x in [('configs',table),('costs',pack)]:
        with (dest/(name+'.csv')).open('xb')as f:f.write(csv_bytes(x))
    return table,meta


def review(folder=ROOT,schedules=HERE/'schedules.json'):
    def read(k):return json.loads((folder/(k+'.json')).read_bytes())
    menu=read('menu')
    need(np.max(abs(library(schedules)-np.array([r['angle']for r in menu])))<1.e-12,'angle origin')
    table,pack,meta=summarize(menu,read('times'))
    for name,x in [('configs',table),('costs',pack)]:
        with (folder/(name+'.csv')).open(encoding='utf8')as f:y=list(csv.DictReader(f))
        for a,b in zip(x,y,strict=True):
            need(a.keys()==b.keys() and max(abs(float(b[k])-v)for k,v in a.items())<1.e-8,name)
    old=read('audit')
    for k,v in meta.items():
        need(abs(v-old[k])<1.e-8,k)
    return meta


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path)
    cli.add_argument('--schedules',type=Path,default=HERE/'schedules.json')
    args=cli.parse_args()
    if args.output:build(args.output,args.schedules)
    print(review(args.output or ROOT,args.schedules))

