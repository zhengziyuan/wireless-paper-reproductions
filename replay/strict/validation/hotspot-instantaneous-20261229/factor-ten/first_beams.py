"""Same-input checks of two initial beams and three first log-QT updates."""
import math
import numpy as np
from pathlib import Path
import sys,json

HERE=Path(__file__).resolve().parent
if (HERE.parent.parent/'hotspot-fig9-20261229').is_dir():
    sys.path.insert(0,str(HERE.parent.parent/'hotspot-fig9-20261229'/'aperture'))
    from beam_equations import initialize,solve,need
else:
    from active import initialize,solve,need
NAMES=('AO','TwoStage','NoRIS','RandRIS')


def decode(row):
    return np.array(row['real'])+1j*np.array(row['imag'])


def compress(q):
    d={k:q[k] for k in ('index','direct','nhu','cascade','phi0','initial','direct_initial')}
    d['phase']=q['phase']['phi']
    a=[np.atleast_2d(q[k]['active']) for k in NAMES]
    need(all(r.shape[1]==9 and len(r)>0 and set(r[:,-1])<={0,1}for r in a),'solver table')
    need(np.array_equal(a[0][0],a[3][0]),'same first AO and random beam')
    d['native']=[t[0].tolist()for t in a[:3]]
    d['warm']=[int(t[1:,-1].sum())for t in a]
    return d


def inspect(x,users,digest):
    u=users
    D=decode(x['direct']).reshape(u,16)
    A=decode(x['cascade']).reshape(u,25,16)
    G=decode(x['nhu']).reshape(16-u,16)
    p=decode(x['phi0']).reshape(25)
    z=decode(x['phase']).reshape(25)
    need(1<=u<=6 and np.max(abs(abs(np.r_[p,z])-1))<1.e-10,'units')
    h0=D+np.einsum('umk,m->uk',A,p)
    h1=D+np.einsum('umk,m->uk',A,z)
    goals=np.full(16-u,10.**.3)
    initial=np.r_[np.full(u,.001),goals]
    y=decode(x['initial'])
    t=decode(x['direct_initial'])
    init=[]
    for H,previous in [(h0,y),(D,t)]:
        v,info=initialize(np.vstack((H,G)),initial,1.,100.)
        init.append([float(np.max(abs(previous-v))),float(abs(np.linalg.norm(previous)**2-np.linalg.norm(v)**2)),
                     float(info['absolute']),float(info['primal'])])
    rows=[]
    for j,(H,before)in enumerate([(h0,y),(h1,y),(D,t)]):
        w,proof,_=solve(H,G,before,1.,100.,goals)
        gap,primal,minorant,stationary,margin,objective,true,steps,retry=x['native'][j]
        need(gap<=1.e-7 and primal<1.e-8 and minorant<1.e-8 and margin>=-1.e-8 and
             steps in range(60) and retry in (0,1),'native gate')
        rows.append([objective,float(proof['objective']),true,float(proof['true_rate']),
                     gap,float(proof['absolute']),primal,float(proof['primal']),int(retry),len(proof['attempts'])-1])
    return [x['index'],digest,init,rows,x['warm']]


def stats(table,links):
    need(len(table)==len(links)>0,'complete rows')
    need([r[1]for r in table]==links and len(set(links))==len(links),'trajectory links')
    need([v[0]for v in table]==list(range(table[0][0],table[0][0]+len(links))),'input order')
    base=np.array([v[2] for v in table])
    a=np.array([v[3] for v in table])
    warm=np.array([v[4]for v in table])
    n=len(table)
    need(base.shape==(n,2,4) and a.shape==(n,3,10)and warm.shape==(n,4),'method order')
    need(np.isfinite(base).all()and np.min(base)>=0 and np.max(base)<1.e-7,'same initialization')
    need(np.isfinite(a).all()and np.min(a[:,:,4:])>=0 and np.max(a[:,:,4:6])<=1.e-7 and np.max(a[:,:,6:8])<1.e-8,'solver checks')
    need(np.all((a[:,:,8]==0)|(a[:,:,8]==1))and np.all(np.isin(a[:,:,9],[0,1,2]))and
         np.all(warm>=0)and np.equal(warm,np.floor(warm)).all(),'restart indicators')
    delta=np.abs(a[:,:,:4:2]-a[:,:,1:4:2])
    need(np.max(delta)<1.e-7,'same objectives')
    need(np.min(a[:,:,2:4]-a[:,:,:2])>=-1e-8,'QT inequality')
    return dict(count=n,minimum_power_solves=2*n,updates=3*n,
                initial_max=base.max(axis=(0,1)).tolist(),update_max=delta.max(axis=(0,1)).tolist(),
                max_gap=a[:,:,4:6].max(axis=(0,1)).tolist(),max_primal=a[:,:,6:8].max(axis=(0,1)).tolist(),
                native_cold=[[r[0],NAMES[j]]for r in table for j,v in enumerate(r[3]) if v[8]],
                native_warm=warm.sum(axis=0).tolist(),python_attempts_rejected=int(a[:,:,9].sum()))


def replay():
    def read(f):return json.loads((HERE/f).read_bytes())
    results=[item for i in range(0,1000,100) for item in read(f'controls-{i:04d}.json')]
    links=[row[-1]for i in range(0,1000,50)for row in read(f'mt-{i:04d}.json')]
    need(results[0][0]==0 and len(results)==1000,'whole bank')
    totals=stats(results,links)
    need(totals==read('controls.json'),'published metrics')
    q=read('example.json')
    r=inspect(q,6,links[q['index']])
    stats([r],[r[1]])
    for j in (2,3):
        np.testing.assert_allclose(np.array(r[j],float)[:,:8],np.array(results[r[0]][j],float)[:,:8],atol=1.e-8,rtol=0.)
    return totals


if __name__=='__main__':
    print(replay())
