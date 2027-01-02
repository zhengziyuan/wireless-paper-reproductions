"""Distinguish the risk of one receiver from the risk of any miss in a frame."""
import json
import math
import numpy as np
from coverage_probability import records,unpack
from corrected_rows import STAT,write_table
from shared_model import P,HIGH,HERE,link,config,need
from tail_study import input_set,review,TARGET

SCHEMES=('Moment','Individual','Frame')


def probability_column(folder):
    book={}
    for r in records(folder):
        stem=('common-fields'if r['group']=='field'else'frames')
        key=(f"{stem}/{r['group']}-{r['case']:02}.json",r['method'],r['user'])
        need(key not in book,'unique CDF')
        book[key]=r['outage']
    need(len(book)==1350,'links')
    return book


def rates(draws,w,phase,k,method):
    """Form the direct and cascaded paths in the beam domain."""
    h,g,b=draws
    field=h@w
    if method!='NoRIS':
        field[:,k:]+=b@(phase[None,:,None]*(g@w))
    signal=abs(field)**2
    want=np.diagonal(signal,axis1=1,axis2=2).copy()
    signal[:,np.arange(16),np.arange(16)]=0.
    return want/(1.+signal.sum(axis=2))


def setting(folder,i,book):
    u=i%6+1;k=16-u;db=(i//6)*10
    frames=input_set(i,folder)
    draws=link(config(db,u),0,1000)[:3]
    rows=[];paired=[]
    banks={}
    for j,(source,rule) in enumerate(zip([None,'reliability','frame-risk'],SCHEMES,strict=True)):
        if source is not None:
            q=json.loads((folder/source/f'design-{i:02}.json').read_bytes())
            n=len(q['slots'])
            need(q['scene']==i and q['U']==u and q['db']==db and q['source']==[v[0]for v in frames],'origin')
            need(abs(q['chance']-(TARGET if j==1 else TARGET/k))<1.e-12,'allocation')
            # Recompute the inversion at the selected powers.
            results=review(q,frames)
        else:
            n=len(frames)
        for m in STAT:
            missed=np.zeros((1000,k),dtype=bool)
            probs=np.empty(k);users=[];mean=np.zeros((1000,16))
            for a in range(n):
                if source is None:
                    idx=a
                else:
                    trial=q['trials'][q['slots'][a]]
                    idx=trial['source']
                name,v,scope=frames[idx]
                r=v['designs'][m]
                old=unpack(r['W'])
                if source is None:
                    ids=scope
                    W=old
                    probs[ids]=[book[name,m,b] for b in ids]
                else:
                    ids=trial['active']
                    chosen=trial['attempts'][m]
                    t=np.array(chosen['p'])
                    W=np.zeros_like(old)
                    W[:,ids]=old[:,ids]*np.sqrt(t[:-1])/np.linalg.norm(old[:,ids],axis=0)
                    W[:,k:]=old[:,k:]*np.sqrt(t[-1])/np.linalg.norm(old[:,k:])
                    probs[ids]=chosen['miss']
                need(set(ids).issubset(scope)and abs(np.linalg.norm(W)**2-P)<1.e-7,'feasible')
                users.extend(ids)
                S=rates(draws,W,unpack(r['phase']),k,m)
                missed[:,ids]=S[:,ids]<HIGH
                R=np.log2(1.+S)
                if source is None:
                    need(max(abs(R[:,k:].sum(axis=1)-r['mc']['samples']))<1.e-7,'moment rate')
                    need(max(abs(R.mean(axis=0)-r['mc']['users']))<1.e-7,'moment user ordering')
                    need(max(abs(missed[:,ids].mean(axis=0)-[r['mc']['outage'][b]for b in ids]))<1.e-9,'moment outage')
                mean+=R/n
            need(sorted(users)==list(range(k)),'each protected receiver exactly once')
            actual=missed.any(axis=1)
            net=mean[:,k:].sum(axis=1)
            if source is not None:
                for state in [q['rates'][m],results[m]]:
                    need(max(abs(net-state['samples']))<1.e-7,'rates')
                    need(max(abs(probs-state['conditional']))<1.e-7,'conditional')
                    need(max(abs(missed.mean(axis=0)-state['sample']))<1.e-10,'marginal draws')
            need(0.<=probs.min() and probs.max()<=1.,'probability')
            # Each user has an independent direct fading row. The schedule,
            # beam powers and phases have been fixed before drawing them.
            exact=1.-math.prod(1.-z for z in probs)
            upper=min(1.,math.fsum(probs))
            need(max(probs)<=exact+1.e-12 and exact<=upper+1.e-12,'union')
            if j==2:need(upper<.10,'risk budget')
            if j==1:need(max(probs)<.10,'risk per receiver')
            banks[rule,m]=net
            rows.append(dict(db=db,U=u,method=m,policy=rule,protected=k,slots=n,duty=1./n,
                exact_any=exact,any_union_bound=upper,max_individual=float(max(probs)),
                observed_any=float(actual.mean()),miss_frames=int(actual.sum()),frames=len(actual),
                observed_misses=float(missed.sum(axis=1).mean()),expected_misses=float(probs.sum()),
                hot_mean=float(net.mean()),hot_se=float(net.std(ddof=1)/np.sqrt(len(net))),
                lowest_protected=float(mean[:,:k].mean(axis=0).min())))
    for m in STAT:
        for a,b in [('Individual','Moment'),('Frame','Moment'),('Frame','Individual')]:
            x=banks[a,m]-banks[b,m]
            paired.append(dict(db=db,U=u,method=m,policy=a,base=b,change=float(x.mean()),
                              paired_se=float(x.std(ddof=1)/np.sqrt(1000.))))
    return rows,paired


def chart(rows):
    from corrected_figures import top,series,scale,axis,footer,INK
    h=1070
    keys=['Direct','Trust','Alternating']
    c=top(h,'10d    |    Will every protected user meet the target?',
          'Alternating design    /    +3 dB while served    /    One frame contains every assigned slot',
          keys,dict(zip(keys,['Moment ratio','Individual risk','Frame risk'])))
    c.label(35,152,'Root target 9.99%, acceptance below 10%. The frame policy splits the target equally among protected users.',15,INK)
    subset=[r for r in rows if r['method']=='AO']
    for j,(label,col)in enumerate([('Any miss','exact_any'),('Hotspot sum rate','hot_mean'),('Duty fraction','duty')]):
        y=scale([r[col]+d*1.96*(r['hot_se']if j==1 else 0.) for d in (-1,1)for r in subset])if j==1 else [i/5 for i in range(6)]
        for t,d in enumerate((0,10,20)):
            xy=axis(c,79+369*t,216+261*j,280,151,f'{d} dB    /    {label}',range(1,7),y,
                     'Hotspot users',(.8,6.2))
            for i,tag in enumerate(SCHEMES):
                v=[r for r in subset if r['db']==d and r['policy']==tag]
                need([a['U']for a in v]==list(range(1,7)),'series')
                series(c,xy,keys[i],[(a['U'],a[col],a['hot_se'])for a in v],se=(j==1),shift=(i-1)*3)
    return footer(c,h,'Top row uses independent protected receivers. Middle row in bit/s/Hz uses 1,000 frames and ±1.96 standard errors.',
         'Bottom row counts the fraction of time assigned to each protected user. Symbols shift slightly to show coincidences.')


def tables(folder=HERE):
    book=probability_column(folder)
    rows=[];pairs=[]
    for i in range(18):
        v,t=setting(folder,i,book)
        rows.extend(v);pairs.extend(t)
    need(len(rows)==len(pairs)==162,'series')
    summary={}
    for rule in SCHEMES:
        q=[v for v in rows if v['policy']==rule]
        summary[rule]={k:[min(v[k]for v in q),max(v[k]for v in q)]for k in
            ('slots','max_individual','exact_any','observed_any','any_union_bound','hot_mean','lowest_protected')}
    return dict(files={'network.csv':write_table(rows),'network-pairs.csv':write_table(pairs),
                'network.svg':chart(rows)},summary=summary)


if __name__=='__main__':
    t=tables()
    for k,s in t['files'].items():
        need((HERE/k).read_bytes()==s.encode('utf8'),k)
    print(t['summary'])
