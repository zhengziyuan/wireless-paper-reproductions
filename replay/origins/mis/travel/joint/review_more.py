"""Independent audit of the visit extensions on saved phase controls."""
from itertools import product
import math
from visit_review import reach,HOME,inspect,geometry,GUARD,need,verify_prices,read,inputs,np


def recheck(item,entry,detail):
    """Check an exhaustive branch bound without using the enumeration routine."""
    em,cells,D=geometry(item)
    k,m=em.shape
    a=k/m**2
    R=1.e-4
    c=2.*k/m*R**2
    m0=detail['normalized']
    proof=entry['proof']
    seq=proof['checks']
    if proof['proof']=='amplitude':
        answer=k-m0+GUARD
        need(not seq,'absolute limit only')
    elif proof['proof']=='common':
        answer=detail['change']
        need(not seq,'shared prices')
    else:
        need(proof['proof']=='separate','proof category')
        x=np.exp(1j*np.asarray(entry['x']))
        grad=np.empty((k,len(D),len(x)))
        raw=np.empty((k,len(D)))
        for j,ii in enumerate(cells):
            z=em*x[:m]
            z[:,ii]*=x[m:]
            field=z.sum(1)
            raw[:,j]=a*abs(field)**2
            g=-2.*a*np.imag(z*field.conj()[:,None])
            grad[:,j,:m]=g
            grad[:,j,m:]=g[:,ii]
        enough=raw+R*np.linalg.norm(grad,axis=-1)+c+GUARD>=m0
        budget=detail['budget']
        # Enumerate projections on the chosen users. Unassigned
        # stations have free completion, verified by forward distances.
        idx=np.array(entry['proof']['subset'])
        need(idx.ndim==1 and idx.dtype.kind in 'iu' and idx.min()>=0 and idx.max()<k and
             (np.diff(idx)>0).all(),'sorted active indices')
        omitted=np.setdiff1d(np.arange(k),idx)
        feasible=reach(enough,D)+reach(enough[::-1],D)[::-1]<=budget
        positions=[np.flatnonzero(valid) for valid in feasible[idx]]
        need(math.prod(map(len,positions))<=1024,'enumeration scope')
        alternatives=set()
        for choices in product(*positions):
            valid=enough.copy()
            valid[idx]=False
            valid[idx,list(choices)]=True
            if (reach(valid,D)[-1]+D[0]).min()<=budget:
                alternatives.add(choices)
        seen=set()
        result=[]
        for z in seq:
            route=np.asarray(z['stops'])
            need(route.dtype.kind in 'iu' and route.shape==(k,) and route.min()>=0
                 and route.max()<len(D),'feasible schedule')
            pair=(np.arange(k),route)
            path=np.r_[0,route,0]
            code=tuple(route[idx])
            need(D[path[1:],path[:-1]].sum()<=budget and enough[pair].all() and code not in seen,
                 'distinct reachable controls')
            seen.add(code)
            w=verify_prices(z['weights'],k)
            need((w[omitted]==0.).all(),'price supported on projected users')
            upper=float(w@(raw[pair]-m0)+R*np.linalg.norm(w@grad[pair])+c+GUARD)
            need(abs(upper-z['upper'])<1.e-9,'individual bound')
            result.append(upper)
        need(seen==alternatives and len(seen)>0,'all feasible projections')
        answer=max(result)
    passed=(answer<=1.e-6 and entry['branch']['passed'] and entry['exact']-m0<=1.e-8)
    need(abs(answer-proof['upper'])<1.e-9 and passed==entry['passed'],'alternative test')
    return passed


def load_all(folder=HOME/'states'):
    rows=[z for p in sorted(folder.glob('*.json')) for z in read(p)]
    seen={}
    for item in inputs():
        code=item['code']
        if code in seen:
            for field in ('K','m','n','trip','values','phi','theta','first','free'):
                need(item[field]==seen[code][field],'duplicate geometry')
        else:
            seen[code]=item
    need([a['code'] for a in rows]==list(seen) and len(rows)==705,'all unique controls in source order')
    return rows,seen


def audit(rows,seen,extras):
    indices={(z['code'],z['times']):z for z in extras}
    need(len(indices)==len(extras),'distinct updates')
    result={}
    for row in rows:
        name=row['code']
        item=seen[name]
        prior=inspect(item,row)
        updated=[]
        value=0.
        for j,t in enumerate(row['levels']):
            key=(name,t['times'])
            if not prior[j]['passed'] or t['value']<value-1.e-10:
                fresh=indices.pop(key)
                need(fresh['previous']==t['value'] and fresh['value']>=t['value']-1.e-9,
                     'retained feasible budget')
                action=fresh
            else:
                action=t
            value=action['value']
            updated.append(action)
        new=dict(row,levels=updated)
        final=inspect(item,new) if any('proof' in d for d in updated) else prior
        for i,entry in enumerate(updated):
            if 'proof' in entry:
                final[i]=dict(final[i],passed=recheck(item,entry,final[i]),change=entry['proof']['upper'])
        result[name]=dict(previous=prior,current=final,action=new)
    need(not indices,'unused updates')
    return result

