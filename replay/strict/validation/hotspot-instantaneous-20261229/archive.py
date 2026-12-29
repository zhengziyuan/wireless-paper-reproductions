"""Rebuild and bind one realization and its complete generated draw stream."""
import hashlib
import json
import numpy as np
from rebuild import scene, stream, norm
from two_phase import derivative
from instant import need, close

CPU_KEYS=('NoRIS','RandRIS','TwoStage','TwoStage_phase','AO','AO_phase')


def state_digest(state):
    return hashlib.sha256(json.dumps(state,sort_keys=True).encode()).hexdigest()


def advance(cfg,before,after):
    f,rng=scene(cfg,before)
    p=f['geometry']['hu_xy_m']
    distances=np.linalg.norm(p[:,None]-p,axis=-1)[np.triu_indices(6,1)]
    need(len(distances)==15 and distances.min()>=10-1e-12 and distances.max()<=20+1e-12,'spacing')
    for k,size in [('direct',(6,16)),('cascade',(6,25,16)),('nhu',(10,16)),('phi0',(25,))]:
        v=f[k]
        need(v.shape==size and np.isfinite(v).all(),'channel dimensions or finite values')
    need(f['noise']==1 and f['power']==100 and norm(f['nhu_target']-10**.3)<1e-12,'normalized link')
    for step,z in enumerate(stream(rng),1):
        need(z.shape==(26,1000) and np.isfinite(z).all(),'complex Gaussian batch')
    need(step==200 and rng.bit_generator.state==after,'full-budget RNG transition')
    score,grad=derivative(f,f['phi0'])
    return dict(start=score,norm=float(np.linalg.norm(grad)),after=state_digest(after))


def timing(cpu):
    data=[cpu[k] for k in CPU_KEYS]
    need(all(np.isfinite(t) and t>=0 for t in data),'elapsed times')
    need(data[2]>=data[3] and data[4]>=data[5],'phase subset')
    return data
