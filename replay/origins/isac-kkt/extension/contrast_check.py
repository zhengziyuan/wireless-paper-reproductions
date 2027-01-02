"""Audit the optional comparison independently, including transfers and chart deltas.

This route computes signal terms once per offered design. The receiving
power enters only through a scalar ratio, with unchanged receiver noise.
No trust-region or plotting code is called here.
"""
import csv
import io
import math
from collections import Counter,defaultdict
import numpy as np
from gather import (HERE,PARENT,read,prep,layout,states,need,GRAZING,TOL,FLOOR)
from channels import NOISE
from model import TINY


def rows(path):
    with path.open(encoding='utf8') as fp:
        return list(csv.DictReader(fp))


def close(a,b):
    need(math.isclose(float(a),float(b),rel_tol=2.e-8,abs_tol=2.e-9),
         ('independent contrast',a,b))


def key(r):
    return int(r['id']),int(r['seed'])


def compatible(p,q):
    return ((p.shape,p.k,p.b,p.rear)==(q.shape,q.k,q.b,q.rear)
            and (p.ris is None)==(q.ris is None) and p.bs>=q.bs
            and (p.ris is None or p.ris>=q.ris))


def rates(sig,inter,factor):
    return math.fsum(math.log1p(a/(i+NOISE/factor))/math.log(2.) for a,i in zip(sig,inter,strict=True))


def main_values(source,selection,configs):
    local={}
    powers={}
    loc=source/'results' if source==PARENT else source
    for i in range(390):
        q=read(loc/f'run-{i:03d}.json')
        local[i]=list(csv.DictReader(io.StringIO(q['csv'])))
        powers[i]=q['powers']
    old={}
    for item in rows(selection/'selection.csv'):
        i=int(item['id'])
        p=configs[i]
        for n in range(1,101):
            j=int(item['s'+str(n)])
            q=configs[j]
            need(compatible(p,q),'main transfer')
            d=local[j][n-1]
            need(key(d)==(j,n),'main label')
            ratio=p.power/q.power
            if p.dbm==q.dbm:
                rate=float(d['rate'])
            else:
                powers_j=powers[j][n-1]
                need(powers_j[0]==n and p.k==2,'two-user transfer')
                rate=rates(powers_j[1:3],powers_j[3:],ratio)
            e=float(d['nmse'])
            old[i,n]=dict(source=j,cosine=float(d['minimum_cosine']),rate=rate,
                          nmse=e,utility=rate-p.rho*e)
    need(len(old)==39000,'one complete selection')
    return old


def field_powers(q):
    x,(w,t,r)=prep(q)
    f=x.field(x.channels(r[None]),t[None])[0]
    s=abs(w.conj().T@f)**2
    sig=np.array([s[k,k] for k in range(x.k)])
    for k in range(x.k):
        s[k,k]=0.
    inter=np.sum(s[:,:x.k],axis=0)
    a=np.sum(s[:,x.k:],axis=0)
    overlap=a@x.desired
    squared=a@a
    norm=1.-overlap**2/(x.energy*squared)
    return sig,inter,overlap,squared,norm


def points(folder,selection,changed):
    chart=rows(folder/'figure_comparison.csv')
    ref=rows(selection/'coordinates.csv')
    need(len(chart)==len(ref)==706,'all published coordinates')
    for row,old in zip(chart,ref,strict=True):
        for k in ('figure','scheme','axis','quantity','id'):
            need(row[k]==old[k],'old chart labels')
        h=int(row['id'])
        pairs=[z for (i,_),z in changed.items() if i==h]
        need(int(row['replacements'])==len(pairs) and
             int(row['passed_replacements'])==sum(int(z['passed']) for z in pairs),'new stop counts')
        axis=dict(utility='utility',y=row['quantity'],x='nmse' if int(row['figure'])==17 else None)
        for key,k in axis.items():
            delta=[float(t[k])-float(t['old_'+k]) for t in pairs] if k else []
            delta.extend([0.]*(100-len(delta)))
            avg=math.fsum(delta)/100
            se=math.sqrt(math.fsum((x-avg)**2 for x in delta)/(99*100))
            close(row['main_'+key],old[key])
            close(row['extra_'+key],float(old[key])+avg)
            close(row['delta_'+key],avg)
            close(row['paired_se_'+key],se)


def audit(folder,source,selection,after,metrics):
    configs=layout()[0][:390]
    old=main_values(source,selection,configs)
    info=read(folder/'challenge.json')
    need(info['threshold']==1.e-7 and info['tie']==1.e-9,'published selection tolerances')
    changed={key(r):r for r in rows(folder/'exchanges.csv')}
    candidates={key(r):r for r in rows(folder/'offers.csv')}
    need(len(changed)==info['picked'] and len(candidates)==info['offered'],'alternative counts')
    totals=Counter()
    choices=defaultdict(dict)
    for item,m in zip(after,metrics,strict=True):
        k=key(item)
        need(k==key(m),'paired source')
        if item['chosen']=='original':
            need(k not in candidates,'duplicate incumbent')
            continue
        origin,n=k
        q=configs[origin]
        sig,inter,a,b,e=field_powers(item)
        count=Counter()
        for i,p in enumerate(configs):
            if not compatible(p,q):
                continue
            count['tested']+=1
            ratio=p.power/q.power
            if (min(a,float(m['after_decimal_overlap']),float(m['after_overlap']))*ratio<=FLOOR
                or b*ratio*ratio<=TINY):
                count['rejected']+=1
                continue
            r=rates(sig,inter,ratio)
            u=r-p.rho*e
            gain=u-old[i,n]['utility']
            if gain>info['threshold']:
                count['above_main']+=1
                choices[i,n][origin]=(u,r,e,gain,ratio)
        for name in ('tested','rejected','above_main'):
            need(count[name]==int(candidates[k][name]),('independent candidate count',k,name))
        totals.update(count)
    for name in ('tested','rejected','above_main'):
        need(totals[name]==info[name],('candidate total',name))
    need(choices.keys()==changed.keys(),'all and only profitable offers')
    for k,t in changed.items():
        j=int(t['extra_id'])
        u,r,e,increment,factor=choices[k][j]
        high=max(v[0] for v in choices[k].values())
        need(high-u<=info['tie']+1.e-10,'offered utility maximum')
        need(int(t['old_source'])==old[k]['source'],'old physical setting')
        for name in ('utility','rate','nmse','cosine'):
            close(t['old_'+name],old[k][name])
        for name,v in zip(('utility','rate','nmse','gain','scale'),(u,r,e,increment,factor),strict=True):
            close(t[name],v)
        residual=max(float(t[p+'_residual']) for p in ('w','phase','rotation'))
        close(t['residual'],residual)
        need(float(t['minimum_cosine'])>GRAZING and (residual<=TOL)==bool(int(t['passed'])),
             'new derivative check')
    points(folder,selection,changed)
    return len(changed)


if __name__=='__main__':
    count=audit(HERE,PARENT,PARENT,states(HERE,'after'),rows(HERE/'pairs.csv'))
    print('Independent comparison with 39,000 original choices, 706 plot points, changes',count)
