"""Finite Euler commands on a common bank of joint physical designs."""
import argparse
import csv
import io
import itertools
import json
import math
import sys
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
from rolling import layout,decode,coordinates,need
from newton_phase import problem,TOL,FLOOR
from second_order import local,retract,measures
from rescan_fields import load_bank

SPACING=(.01,.1,1.,5.)
CASES=(12,42)
STEPS=120
GUARD=1.e-9
TIE=1.e-12
CORNERS=np.asarray(list(itertools.product((0,1),repeat=6)),int)


def settings(k,seeds):
    x=layout()[0][k].active(seeds)
    need(k in CASES and x.b==2*(k==42) and x.m==4 and x.k==2
         and x.watts==1. and x.rho==10. and np.all(x.limits==np.pi/2),'model')
    return x


def bank(files):
    configs=load_bank(files)
    out={}
    for i in CASES:
        data=configs[2000+i]
        need(data['id']==5000+i and np.array_equal(data['config'],layout()[0][i].vector()),'input labels')
        out[i]=[tuple(data[f][j]for f in ('w','phase','angle'))for j in range(100)]
    return out


def commands(r,tick):
    # First row is nearest, with ties rounded towards +infinity.
    z=np.degrees(r)/tick
    base=np.floor(z)
    nearest=np.floor(z+.5)
    chart=base+(np.ceil(z)-base)*CORNERS
    mat=np.vstack([nearest,chart,np.zeros(6)])
    ids=np.unique(mat,axis=0,return_index=True)[1]
    grid=mat[np.sort(ids)].astype(int)
    need(np.array_equal(grid[0],nearest) and max(abs(grid.ravel()))<=round(90./tick),'in limits')
    return grid


def projected_panel(a,angles):
    # Evaluate the zero of the ideal front mask consistently at a
    # mathematically grazing grid command in either language.
    raw,cross,(ang,rot,cosine,physical)=a.response(angles)
    guard=np.min(abs(cosine),axis=(1,2))
    if not a.b and guard.min()<=TIE:
        physical=np.where(abs(cosine)<=TIE,0.,physical)
        m=2*a.k
        taps=(physical[:,:,:m]*a.taps).reshape(len(angles),len(a.pos),a.k,2).sum(3)
        raw=np.concatenate((taps,physical[:,:,m:-2]),axis=2)
        cross=physical[:,:,-2:]
    return raw,cross,cosine[:,0],guard


def batch(x,w,t,angles):
    need(x.size==1 and len(angles)>0 and max(abs(angles.ravel()))<=np.pi/2+1.e-14,'command shape')
    h,b,c1,g1=projected_panel(x.bs,angles[:,:3])
    g,d,c2,g2=projected_panel(x.ris,angles[:,3:])
    bridge=(b*x.cross)@d.conj().swapaxes(1,2)
    field=h+(bridge*t)@g
    z=x.metrics(w[None],field)
    score=np.column_stack([z[k]for k in ('utility','rate','nmse','overlap')])
    limit=np.minimum(g1,g2)
    u=np.column_stack((c1,c2))
    visible=(u>(TIE if not x.b else 0.))
    legal=(z['overlap']>FLOOR)&(z['inv']>0.)
    need(np.isfinite(score).all()and len(score)==len(angles),'command scores')
    return score,limit,visible,legal


def score(x,s):
    w,t,r=s
    need(abs(np.linalg.norm(w)-1.)<1.e-9 and np.max(abs(abs(t)-1.))<1.e-9,'physical input')
    y=x.evaluate(w[None],t[None],r[None])
    return np.array([y[k][0]for k in ('utility','rate','nmse','overlap')])


def choose(x,initial,tick):
    w,t,r=initial
    ids=commands(r,tick)
    a=np.radians(ids*tick)
    V,g,m,ok=batch(x,w,t,np.vstack((r,a)))
    need(ok[0] and max(abs(score(x,initial)-V[0]))<1.e-8,'initial design')
    admitted=ok.copy()
    if x.b==0:admitted&=g>GUARD
    j=1+int(np.argmax(np.where(admitted[1:],V[1:,0],-np.inf)))
    need(admitted[j],'at least one admissible lattice point')
    v=a[j-1]
    raw=dict(tick=float(tick),locations=len(a),admissible=int(sum(admitted[1:])),
         nearest=ids[0].tolist(),selected=ids[j-1].tolist(),
         cosine=g[[0,1,j]].tolist(),nearest_domain=bool(ok[1]),
         nearest_safe=bool(admitted[1]),outside=bool(np.any(abs(np.degrees(v-r))>tick+1.e-9)),
         changed=[int(sum(t!=m[0]))for t in (m[1],m[j])],
         base=V[0].tolist(),rounding=V[1].tolist(),choice=V[j].tolist())
    return raw,(w,t,v)

def fixed(x,state,cap=STEPS):
    """Re-optimize digital beam and unit phases with six commands fixed."""
    calls=steps=0
    radius=.45
    stop='budget'
    start=value=score(x,state)[0]
    r0=state[2].copy()
    for step in range(cap+1):
        z=local(x,0,*state,fix_angles=True)
        need(not z['free'].any()and np.array_equal(state[2],r0),'locked')
        need(abs(z['value']-value)<1.e-7,'consistent value')
        residual=max(measures(x,z,r0))
        if residual<=TOL:
            stop='residual'
            break
        if step==cap:break
        direction,_=problem(x,z,r0,True)
        for j in range(15):
            d,pred,size=direction(radius)
            if j>=10 or pred<=1.e-14:d,pred,size=direction(radius,True)
            candidate=retract(x,*state,d,z['free'],box=False)
            y=score(x,candidate)
            calls+=1
            change=float(y[0]-value)
            if y[3]>FLOOR and change>max(1.e-14,1.e-5*pred):
                ratio=change/max(pred,1.e-14)
                if ratio<.15:radius*=.5
                elif ratio>.75 and size>.8*radius:radius*=2.
                radius=min(1.8,max(1.e-6,radius))
                steps+=1
                state=candidate
                value=y[0]
                break
            radius*=.25
        else:
            stop='no_progress'
            break
    done=score(x,state)
    need(done[0]>=start-1.e-9 and done[3]>FLOOR,'nondecreasing result')
    return dict(calls=calls,steps=steps,reason=stop,residual=float(residual),
                 final=done.tolist(),state=coordinates(state))


def verify(x,initial,raw):
    expected,start=choose(x,initial,raw['tick'])
    for k,v in expected.items():
        if k in ('cosine','base','rounding','choice'):
            need(np.max(abs(np.asarray(v)-raw[k]))<1.e-7,'score '+k)
        else:need(v==raw[k],'command identity '+k)
    s=decode(raw['state'],4)
    v=score(x,s)
    need(np.array_equal(s[2],start[2]) and np.max(abs(v-raw['final']))<1.e-7,'same realized orientation')
    need(v[3]>FLOOR and v[0]>=raw['choice'][0]-1.e-9,'finite admissible')
    z=local(x,0,*s,fix_angles=True)
    res=float(max(measures(x,z,s[2])))
    need(abs(res-raw['residual'])<1.e-6 and (res<=TOL)==(raw['reason']=='residual'),
         'restricted residual')
    need(0<=raw['steps']<=STEPS and raw['steps']<=raw['calls']<=15*STEPS,'budget')


def solve(i,seed,initial):
    x=settings(i,[seed]);rows=[]
    for tick in SPACING:
        v,s=choose(x,initial,tick)
        row=dict(**v,**fixed(x,s))
        verify(x,initial,row)
        rows.append(row)
    return dict(id=i,seed=seed,input=coordinates(initial),rows=rows)


def name(i,seed):
    return f'case-{i:02d}-{seed:03d}.json'


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('destination',type=Path)
    ap.add_argument('--inputs',type=Path,help='optional fresh angular MAT bank')
    ap.add_argument('--first',type=int,default=1)
    ap.add_argument('--last',type=int,default=100)
    opt=ap.parse_args()
    need(1<=opt.first<=opt.last<=100,'seed range')
    opt.destination.mkdir(exist_ok=True,parents=True)
    if opt.inputs is not None:
        data=bank([opt.inputs/f'angular-{k:03d}.mat'for k in CASES])
    for seed in range(opt.first,opt.last+1):
        for i in CASES:
            f=name(i,seed)
            if opt.inputs is None:
                init=decode(json.loads((HERE/'results'/f).read_bytes())['input'],4)
            else:init=data[i][seed-1]
            record=solve(i,seed,init)
            with (opt.destination/f).open('x',encoding='utf8')as g:
                json.dump(record,g,allow_nan=False,separators=(',',':'))
            print(i,seed,[v['reason']for v in record['rows']],flush=True)


if __name__=='__main__':
    main()
