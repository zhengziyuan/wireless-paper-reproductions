"""Receiving-side improvement, conditional on the published channel and model.

Retain both the incoming design and the best finite coordinate proposal,
then apply the coupled trust-region algorithm at the receiving power,
limits and sensing weight. Re-evaluate all accepted complex controls.
"""
from collections import Counter
from pathlib import Path
import argparse
import numpy as np
from scope import (HERE,need,load,diagnostics,mask,probe,CHANGE,DIST,TOL,near,
                   coordinates,read,write)
from newton_phase import search
from direction import refine,TIE
from gather import GRAZING
from precision import utility as accurate

CAP=140


def pivots(x,state,d):
    w,t,r=(s[None]for s in state)
    signs=mask(x.channels(r))>0.
    gain=0.;best=None
    out={}
    for name,step in DIST:
        u,v=probe(x,(w,t,r),np.array([d['utility']]),signs,step,True)
        out[name]=float(u['best'][0])
        if out[name]>gain:
            gain=out[name]
            best=(name,int(u['axis'][0]),(w[0],t[0],v[0]))
    return best,out


def choose(x,options,before):
    # Comparisons closer than TIE never establish a positive effect
    # by themselves. A second comparison uses normalized controls.
    accepted=[p for p in options if p[2]['utility']>=before['utility']-TIE]
    peak=max(p[2]['utility']for p in accepted)
    active=[p for p in accepted if p[2]['utility']>=peak-TIE]
    order=sorted(active,key=lambda q:(q[2]['side'],q[2]['ordinary'],-q[2]['utility']))
    decimal=[]
    origin=None
    selected=options[0]
    for label,s,d in order:
        if label=='incoming':
            break
        gain=d['utility']-before['utility']
        if gain>TIE:
            selected=label,s,d
            break
        if x.archive:
            continue
        if origin is None:
            origin=accurate(x,options[0][1])
            near(float(origin),before['utility'])
        a=accurate(x,s)
        near(float(a),d['utility'])
        inc=float(a-origin)
        decimal.append([label,inc])
        if inc>0.:
            selected=label,s,d
            break
    return selected,decimal


def solve(row):
    x,initial=load(row)
    start=diagnostics(x,initial)
    alt,old=pivots(x,initial,start)
    options=[('incoming',initial,start)]
    starts=[('receiving',0,initial)]
    if max(old.values())>CHANGE:
        starts.append(alt)
    steps=[]
    work=Counter(models=0,trials=0,screened=0,level_checks=0)
    for name,axis,z in starts:
        terminal,flow=search(x,z,cap=CAP)
        q=diagnostics(x,terminal)
        near(flow['after'],q['utility'])
        options.append((name,terminal,q))
        record=dict(start=name,axis=axis,initial=flow['before'],utility=q['utility'],
                    side=q['side'],reason=flow['reason'],steps=flow['steps'],calls=flow['trials'])
        # The additional tangent system assumes locally fixed visibility.
        if q['cosine']>GRAZING and q['side']>TOL and not x.archive:
            corrected,_,note=refine(x,terminal,work)
            r=diagnostics(x,corrected)
            record.update(polish_steps=len(note['path']),polish_reason=note['reason'])
            options.append((name+'-polish',corrected,r))
        steps.append(record)
    (name,s,d),diff=choose(x,options,start)
    after=pivots(x,s,d)[1]
    need(d['utility']>=start['utility']-TIE,'receiving comparison')
    return dict(id=row['id'],seed=row['seed'],source=row['source'],why=row['why'],chosen=name,
                start=old,end=after,work=dict(work),checks=diff,paths=steps,state=coordinates(s))


def solve_files(inputs,outputs,first,stop):
    for i in range(first,stop):
        name=f'group-{i:03d}.json'
        data=read(inputs/name)
        result=[solve(r)for r in data]
        write(outputs/name,result)
        print(name,len(data),dict(Counter(r['chosen']for r in result)))


if __name__=='__main__':
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('directory',type=Path)
    cmd.add_argument('--starts',type=Path,default=HERE/'starts')
    cmd.add_argument('--first',type=int,default=0)
    cmd.add_argument('--stop',type=int)
    opt=cmd.parse_args()
    stop=opt.stop or len(list(opt.starts.glob('group-*.json')))
    need(0<=opt.first<stop,'group range')
    solve_files(opt.starts,opt.directory,opt.first,stop)
