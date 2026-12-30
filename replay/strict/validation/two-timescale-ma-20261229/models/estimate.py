"""Figure 17. Independent copies of the same draws at every error amplitude."""
from pathlib import Path
import sys
import numpy as np
if __name__ == '__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent))

from physics import generated, scenario

DELTAS = tuple(i/50 for i in range(51))


def estimate(n, g, level, cache=None):
    if n not in (4,6) or not 0<=g<100 or not 0<=level<=50:
        raise ValueError('configuration')
    if cache is None:
        cache = {}
    if (n,g) not in cache:
        distance, t, p, _, rng = generated(n, n-1, g)
        true = distance[:,None]*np.c_[np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)]
        cache[n,g] = (distance,t,p,true,rng.bit_generator.state,rng)
    distance,t,p,true,state,rng=cache[n,g]
    rng.bit_generator.state=state
    a=DELTAS[level]
    shifted=true+rng.uniform(-a,a,true.shape)
    radius=np.linalg.norm(shifted,axis=1)
    angles=np.arcsin(shifted[:,2]/radius)
    azimuth=np.arctan2(shifted[:,1],shifted[:,0])
    return dict(distances_m=radius.tolist(),elevation=angles.tolist(),azimuth=azimuth.tolist())


def design_scene(estimated):
    d=np.asarray(estimated['distances_m'])
    t=np.asarray(estimated['elevation'])
    p=np.asarray(estimated['azimuth'])
    return (np.column_stack((np.cos(t)*np.sin(p),np.sin(t))),
            (1e-4*d**(-2.8))/1e-11,100.,None)


def inputs(n, indices):
    cache={}
    return [estimate(n, g, k, cache) for g,k in indices]


def received(n,g,positions,mode,scene=None):
    """Batch the original instantaneous receiver over 1,000 true channels."""
    if scene is None:
        scene=scenario(n,n-1,g,100.)
    d,gain,k,z=scene
    phase=np.exp(2j*np.pi*(positions@d.T))
    beta=gain*1e-11
    h=phase*np.sqrt(beta*k/(k+1))+z*np.sqrt(beta/(k+1))
    if mode=='MRT':
        w=h/np.sqrt((abs(h)**2).sum(axis=(1,2),keepdims=True))
    else:
        assert mode=='ZF'
        w=h@np.linalg.inv(h.conj().swapaxes(1,2)@h)
        w=w/np.linalg.norm(w,axis=1,keepdims=True)/np.sqrt(n-1)
    y=h.conj().swapaxes(1,2)@w
    s=abs(y)**2
    signal=np.diagonal(s,axis1=1,axis2=2)
    rate=np.log2(1+signal/(s.sum(axis=2)-signal+1e-11)).sum(axis=1)
    i=np.arange(n-1)
    y[:,i,i]=0.
    return rate,float(abs((abs(w)**2).sum(axis=(1,2))-1).max()),float(abs(y).max())

