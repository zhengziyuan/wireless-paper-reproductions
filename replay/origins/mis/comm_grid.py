"""Recompute one distinct aperture pair or list all experimental keys."""
import argparse
from math import prod
from pathlib import Path
import json
import numpy as np
from aperture import unpack,need,read,COMM,HERE
from communication import Downlink,optimize,SNR

TOTAL=6000
STEPS=32
TOP=6
CAP=500


def key(m,n,k):
    # No overlap and complete fixed overlap are both single surfaces.
    if not prod(n) or list(n)==list(m):n=[0,0]
    return f'{m[0]}x{m[1]}-{n[0]}x{n[1]}-{k}'


def parse(code):
    m,n,k=code.split('-')
    shape=lambda s:list(map(int,s.split('x')))
    return shape(m),shape(n),int(k)


def controls(r,printed=False):
    m,n=r['first'],r['second']
    if printed:m,n=m[::-1],n[::-1]
    k=r['K']
    total=m
    if r['figure']==10:
        size=round(r['SMS_elements']**.5)
        need(size*size==prod(m)+prod(n),'element split')
        total=[size,size]
    return key(m,n,k),key(m,[0,0],k),key(total,[0,0],k)


def ordering(rows):
    out=dict(fixed={},users={},splits={},map={},extra={})
    for series in (7,8,11,10,9):
        for r in rows:
            if r['figure']!=series:continue
            for printed in (False,True):
                a,b,c=controls(r,printed)
                out['fixed'][b]=out['fixed'][c]=None
                if a==b:continue
                group='users'if series in (7,8,11)else ('splits'if series==10 else 'map')
                if a not in out['users']:out[group][a]=None
    # The extra 12 by 12 sweep follows a local script. It is not a panel.
    m=[12,12];k=8
    for i in range(7,13):
        for j in range(1,13):
            a=key(m,[i,j],k)
            if a not in out['fixed']:out['extra'][a]=None
    z={j:list(v)for j,v in out.items()}
    all_keys=[a for v in z.values()for a in v]
    need(len(all_keys)==len(set(all_keys)),'each physical problem once')
    return z


def fixed_id(code):
    m,_,k=parse(code)
    return key(m,[0,0],k)


def design(code,fixed=None,count=TOTAL,top=TOP):
    m,n,k=parse(code)
    model=Downlink(m,n,k)
    need((fixed is not None)==(model.n>0),'stationary comparison')
    z=unpack(fixed['phi'])if fixed else None
    q,_=optimize(model,count=count,top=top,steps=STEPS,cap=CAP,baseline=z)
    if fixed:
        need(fixed['first']==m and fixed['users']==k and not prod(fixed['second']),'fixed geometry')
        need(q['score']>=fixed['score']-1.e-8,'same aperture with constant second layer')
    need(q['score']<=SNR*prod(m)**2+1.e-8,'coherent ceiling')
    return q


def load(label,folder=None):
    path=folder or HERE/'communications'
    out={}
    for f in sorted(path.glob(label+'-*.json')):
        q=read(f)
        need(not out.keys()&q.keys(),'unique records')
        out.update(q)
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--code',help='Example 1x64-1x36-2')
    parser.add_argument('--list',action='store_true')
    parser.add_argument('--output',type=Path)
    a=parser.parse_args()
    order=ordering(read(COMM/'configurations.json'))
    if a.list:
        for name,keys in order.items():print(name,*keys)
        return
    code=a.code or '1x64-1x36-2'
    [name]=[g for g,v in order.items()if code in v]
    control=load('fixed')[fixed_id(code)] if name!='fixed'else None
    q=design(code,control,200 if name=='extra'else TOTAL)
    print(code,q['score'],q['certificate']['return_reason'],q['certificate']['gradient'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)


if __name__=='__main__':main()
