"""Motion-constrained scheduling with shared phases and fixed user order.

A move by one row or one column costs one. Start at the upper-left stop,
serve users in increasing azimuth order and return to the starting stop.
"""
from itertools import product
from pathlib import Path
import argparse
import json
import math
import sys
import numpy as np

HOME=Path(__file__).resolve().parent
ROOT=HOME.parent
sys.path.insert(0,str(ROOT))
from main_communication import axes,candidates,best,key,power,need

MULTIPLES=(0,1,2,4,8,16)
LIMIT=10000000
EPS=1.e-6


def dimensions(m,n):
    h,w=m[0]-n[0]+1,m[1]-n[1]+1
    need(min(*n,h,w)>0 and h*w>1,'mobile geometry')
    return h,w


def transform(t):
    """Minimum prior cost plus Manhattan travel. Last two axes are physical."""
    z=t
    for axis in (-1,-2):
        if t.shape[axis]==1:continue
        j=np.arange(t.shape[axis])
        if axis==-2:j=j[:,None]
        # Positions to the left and right, then above and below.
        a=np.minimum.accumulate(z-j,axis=axis)+j
        b=np.flip(np.minimum.accumulate(np.flip(z+j,axis),axis=axis),axis)-j
        z=np.minimum(a,b)
    return z


def feasible(a,levels):
    """Shortest closed visit length for each specified linear SNR floor."""
    k,h,w=a.shape
    levels=np.asarray(levels,float).reshape(-1,1,1)
    home=np.arange(h)[:,None]+np.arange(w)
    cost=np.where(a[0]>=levels,home,LIMIT)
    for row in a[1:]:
        cost=np.where(row>=levels,transform(cost),LIMIT)
    return np.minimum((cost+home).min(axis=(1,2)),LIMIT)


def solve(a,budgets):
    """Parallel binary searches on actual user-stop values. No dB interpolation."""
    values=np.unique(a)
    budgets=np.asarray(budgets,int)
    need(np.isfinite(values).all()and values.min()>=0. and
         budgets.min()>=0 and budgets.max()<LIMIT,'finite table and budgets')
    low=np.zeros(len(budgets),int)
    high=np.full(len(budgets),len(values),int)
    while np.max(high-low)>1:
        mid=(high+low)//2
        ok=feasible(a,values[mid])<=budgets
        low=np.where(ok,mid,low)
        high=np.where(ok,high,mid)
    score=values[low]
    cost=feasible(a,score)
    next_score=np.r_[values,np.inf][low+1]
    need(np.all(cost<=budgets) and np.all(feasible(a,next_score)>budgets),
         'attained and next larger score excluded')
    return score,cost


def geometry(a):
    k,h,w=a.shape
    xy=np.indices((h,w)).reshape(2,-1).T
    moves=np.abs(xy[:,None,:]-xy[None,:,:]).sum(axis=2)
    return moves


def length(route,dist):
    r=np.r_[0,np.asarray(route,int),0]
    return int(dist[r[:-1],r[1:]].sum())


def recover(a,level,dist):
    """Independent dense shortest path with backpointers for presentation."""
    first=dist[0]
    site=a.reshape(len(a),-1)
    cost=np.where(site[0]>=level,first,LIMIT)
    back=[]
    for row in site[1:]:
        y=cost[:,None]+dist
        back.append(np.argmin(y,axis=0))
        cost=np.where(row>=level,y.min(axis=0),LIMIT)
    last=int(np.argmin(cost+first))
    need(cost[last]+first[last]<LIMIT,'attainable floor')
    route=[last]
    for f in reversed(back):route.append(int(f[route[-1]]))
    route.reverse()
    need(length(route,dist)==cost[last]+first[last] and
         site[np.arange(len(site)),route].min()>=level,'integer route')
    return route


def cases():
    for f,j,m,n,k,t in axes():
        if f>=9 and math.prod(n) and m!=n:
            yield f,j,m,n,k,t


def tables():
    data,bounds=candidates(ROOT)
    for f,j,m,n,k,t in cases():
        code=key(m,n,k)
        source,z=best(data[code])
        first=key(m,(0,0),k)
        h,w=dimensions(m,n)
        fixed=best(data[first])[1]['score']
        if f==10:
            side=math.isqrt(math.prod(m)+math.prod(n))
            ref=key([side,side],(0,0),k)
        else:ref=first
        compare=best(data[ref])[1]['score']
        bound=bounds[ref]
        need(compare<=bound+1.e-7,'static bound')
        item=dict(figure=f,point=j,K=k,m=m,n=n,code=code,source=source,
                  first=fixed,compare=compare,ceiling=bound,
                  phi=z['phi'],theta=z['theta'])
        a=power(m,n,z,np.linspace(-60.,60.,k)).reshape(k,h,w)
        need(abs(a.max(axis=(1,2)).min()-z['score'])<2.e-8,'unrestricted main value')
        yield item,a


def plan(item,a):
    k,h,w=a.shape
    trip=2*(h+w-2)
    fees=trip*np.array(MULTIPLES,dtype=int)
    values,costs=solve(a,fees)
    dist=geometry(a)
    free=float(a.max(axis=(1,2)).min())
    first=np.argmax(a.reshape(k,-1),axis=1)
    direct=length(first,dist)
    # Tolerance on the unrestricted score avoids classifying
    # machine roundoff as a need for an extra mechanical move.
    thresholds=[free-1.e-8,.95*free,item['ceiling']+EPS]
    travel=feasible(a,thresholds)
    need(int(travel[0])<=direct and int(travel[1])<=int(travel[0]),'exact schedule reduces travel')
    need((np.diff(values)>=0.).all() and values.max()<=free+1.e-10,'nested movement')
    routes=[]
    for value,cost,fee in zip(values,costs,fees,strict=True):
        r=recover(a,value,dist)
        need(length(r,dist)==cost and cost<=fee,'dense/transformed costs')
        routes.append(r)
    special=[recover(a,level,dist)if price<LIMIT else [-1]*k
             for level,price in zip(thresholds,travel,strict=True)]
    for r,t in zip(special,travel,strict=True):
        if t<LIMIT:need(t==length(r,dist),'minimum motion')
    return dict(item,trip=trip,naive=direct,direct=first.tolist(),free=free,points=list(MULTIPLES),
               costs=costs.tolist(),values=values.tolist(),routes=routes,
               goals=[int(i)if i<LIMIT else -1 for i in travel],paths=special)


def tests():
    """Exhaustive short paths including ties, fixed axes and an unreachable level."""
    rng=np.random.default_rng(36164)
    total=0
    for h,w,k in [(1,4,3),(3,1,4),(2,3,4),(3,3,3)]:
        for rep in range(3):
            a=rng.integers(0,13,(k,h,w)).astype(float)
            dist=geometry(a)
            options=list(product(range(h*w),repeat=k))
            total+=len(options)
            exact=np.array([a.reshape(k,-1)[np.arange(k),s].min()for s in options])
            work=np.array([length(s,dist)for s in options])
            fees=np.arange((h+w-2)*(k+1)+1)
            scores,prices=solve(a,fees)
            for b,v,q in zip(fees,scores,prices,strict=True):
                need(v==exact[work<=b].max()and q==work[exact>=v].min(),'enumeration')
                need(length(recover(a,v,dist),dist)==q,'recovery')
            need(feasible(a,[14])[0]==LIMIT,'impossible')
    return total


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('figure',type=int,choices=(9,10,11))
    cli.add_argument('point',type=int,help='zero-based point in the released table')
    cli.add_argument('--budget',type=int,help='closed walk length in grid edges')
    opt=cli.parse_args()
    selected=next(((z,m)for z,m in tables()
                   if z['figure']==opt.figure and z['point']==opt.point),None)
    if selected is None:cli.error('provide an existing point with more than one stop')
    meta,matrix=selected
    if opt.budget is None:print(json.dumps(plan(meta,matrix),allow_nan=False))
    else:
        if not 0<=opt.budget<LIMIT:cli.error('budget must be between 0 and 9999999')
        s,L=solve(matrix,[opt.budget])
        print(json.dumps(dict(snr=float(s[0]),used=int(L[0]),
                   sequence=recover(matrix,s[0],geometry(matrix)))))
