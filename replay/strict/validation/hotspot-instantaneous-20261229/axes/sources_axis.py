"""Declared chapter sweeps, using the seed, dimension and draw order of each point."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
from instant import need
from rebuild import scene,stream


def axis(cfg,u,db):
    need(1<=u<=6 and u==int(u),'users')
    need(db in [10,20]or u==1 and db in range(0,22,3)or u==6 and db in range(0,25,3),'Rician setting')
    r=deepcopy(cfg)
    r['reported'].update(U=u,K=16-u,kappa_satellite_db=db)
    need(r['reported']['subsurface_element_count']==28000 and r['reported']['M']==25,'aperture')
    return r


def digest(s):
    return hashlib.sha256(json.dumps(s,sort_keys=True).encode()).hexdigest()


def series(u):
    return [10,20]+(list(range(0,22,3))if u==1 else list(range(0,25,3))if u==6 else [])


def cursors(cfg,u):
    """Match the default generator at a point, including the unused AO draws."""
    q=axis(cfg,u,20)
    t=q['tuned_not_reported']
    need(t['seed']==3309957 and t['monte_carlo_realizations']==1000 and
         t['ao_max_iterations']==200 and t['randomization_count']==1000,'settings')
    rng=np.random.default_rng(t['seed'])
    states=[]
    buf=np.empty((52,1000))
    for i in range(1000):
        state=rng.bit_generator.state
        states.append([i,state])
        f,rng=scene(q,state)
        need(f['direct'].shape==(u,16) and f['nhu'].shape==(16-u,16),'sizes')
        for _ in range(200):
            rng.standard_normal(out=buf)
        if i in (0,499,999):
            for db in set((10,series(u)[-1])):
                f,control=scene(axis(cfg,u,db),state)
                for z in stream(control):
                    need(z.shape==(26,1000),'original block')
                need(rng.bit_generator.state==control.bit_generator.state,'transition')
    return dict(users=u,starts=states,last=rng.bit_generator.state)
