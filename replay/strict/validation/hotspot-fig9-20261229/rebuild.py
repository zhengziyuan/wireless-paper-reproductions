"""Generate exactly the channel and random draws for a retained phase subproblem."""
import numpy as np
from scenario_geometry import sample_scenario


def norm(values):
    return float(np.max(np.abs(values)))


def scene(config,before):
    t=config['tuned_not_reported']
    n=config['reported']['subsurface_element_count']
    if n not in range(4000,28001,4000):
        raise ValueError('subsurface aperture')
    rng=np.random.default_rng(t['seed'])
    rng.bit_generator.state=before
    f=sample_scenario(config,rng)
    f['cascade']*=n/28000
    return f,rng


def stream(rng):
    """One 26 by 1000 complex Gaussian array per allowed AO step."""
    for _ in range(200):
        yield (rng.standard_normal((26,1000))+1j*rng.standard_normal((26,1000)))/np.sqrt(2)


def evaluate(f,phi,w):
    hu=f['direct']+np.tensordot(f['cascade'],phi,axes=(1,0))
    z=np.vstack([hu,f['nhu']])@w
    desired=np.diagonal(z)
    und=z-np.diag(desired)
    interference=np.sum(abs(und)**2,axis=1)+f['noise']
    sinr=abs(desired)**2/interference
    return sinr,float(np.log2(1+sinr[:6]).sum()),float(np.sum(abs(w)**2)),desired[:6]/interference[:6]


def c2(a):
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def decode(item):
    return np.asarray(item['real'])+1j*np.asarray(item['imag'])
