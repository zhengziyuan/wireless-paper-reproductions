"""Exact solutions for Figures 7 and 11 when at most two rays are distinct.

The upper and lower constructions use the independent translation-path
theorem under ../../strict/validation/mis-communications-20261229/preprint.
Here both layers and their offset ordering are transposed, then assessed
directly under the recovered orientation. All user azimuths are retained.
"""
import sys
import numpy as np
from aperture import HERE,COMM,read,need,pack,unpack
from comm_grid import key

Y=1.e-8


def settings():
    yield [1,2],[1,1],4
    yield [1,2],[0,0],4
    for k in (2,4):
        for w in (36,16,4,0):yield [1,64],([1,w]if w else [0,0]),k
    for d in (6,4,2,0):yield [8,8],[d,d],2


def global_optima():
    # The earlier implementation puts cosine on the row coordinate.
    # Pass the transposed aperture, including the second layer.
    old=sys.path.copy()
    try:
        sys.path[:0]=[str(COMM/'preprint'),str(COMM)]
        from pair_users import optimum
    finally:
        sys.path[:]=old
    entries=[]
    for m,n,k in settings():
        angles=[-60,60]if k==2 else [-60,-20]
        need(k==2 or m[0]==1,'only two distinct rays')
        cert=optimum(m[::-1],n[::-1],angles)
        f=cert['state']
        def transpose(name,shape):
            return pack(unpack(f[name]).reshape(shape[::-1]).T.ravel())
        def shift(s):
            return (s%(m[0]-n[0]+1))*(m[1]-n[1]+1)+s//(m[0]-n[0]+1)
        pair=[shift(i)for i in cert['choices']]
        schedule=pair if k==2 else pair+pair[::-1]
        q=dict(first=m,second=n,users=k,code=key(m,n,k),
               phi=transpose('phi',m),theta=transpose('theta',n),
               score=cert['peak'],slots=cert['offsets'],assign=schedule)
        verify(q)
        entries.append(q)
    return entries


def verify(q):
    from main_communication import power
    m,n,k=q['first'],q['second'],q['users']
    need(key(m,n,k)==q['code'] and (m,n,k)in list(settings()),'physical control')
    a=power(m,n,q,np.linspace(-60.,60.,k))
    need(a.shape==(k,q['slots']),'all positions')
    if k==4:
        need(max(abs(a-a[::-1]).ravel())<Y,'opposite directions')
    assigned=np.asarray(q['assign'])
    need(assigned.shape==(k,)and min(assigned)>=0 and max(assigned)<q['slots'],'schedule')
    exact=q['score']
    need(max(abs(a[np.arange(k),assigned]-exact))<Y and abs(a.max(1).min()-exact)<Y,
         'exact achievable level')
    return a


def verified(root=HERE):
    rows=read(root/'two-rays.json')
    points=list(settings())
    need(len(rows)==len(points)==14,'two-ray coverage')
    results={}
    for r,s in zip(rows,points,strict=True):
        need((r['first'],r['second'],r['users'])==s,'input order')
        w=verify(r)
        results[r['code']]=dict(r,per_user=w.max(1).tolist(),
                                 certificate=dict(passed=True,method='translation_path'))
    return results


def recap(rows):
    return dict(cases=len(rows),pairs=sum(q['slots']**2 for q in rows),
                fields=sum(q['slots']*q['users']for q in rows))


if __name__=='__main__':
    raw=global_optima()
    existing=verified()
    for v in raw:
        prior=existing[v['code']]
        need(abs(prior['score']-v['score'])<1.e-8 and prior['slots']==v['slots'],
              'upper bound and attainment')
    print(recap(raw))
