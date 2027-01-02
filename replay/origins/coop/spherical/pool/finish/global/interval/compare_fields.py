"""Compare interval midpoints with the double-precision signed-distance model.

This is a diagnostic only. The actual interval verifier imports none
of these floating-point code paths and uses no hand-tuned tolerances.
"""
from pathlib import Path
import json
import sys
import numpy as np

from dyadic import S, require
from physical import TERMINALS, RV
from grid import pairs
from certify import HERE

sys.path.insert(0,str(HERE.parent))
from envelope import material, channels


def mid(x):
    return (x.lo+x.hi)/(2*S)


def complex_mid(z):
    return complex(mid(z[0]),mid(z[1]))


def array(v):
    return np.array([complex(a/S,b/S) for a,b in zip(v.real,v.imag,strict=True)])


def compare():
    cfgs,_ = material()
    got = {}
    def challenge(name,z,w):
        a,b = np.asarray(z),np.asarray(w)
        require(a.shape==b.shape and np.isfinite(a-b).all(),name)
        count,delta = got.get(name,(0,0.))
        # Normalize each vector/matrix by its own strongest entry.
        scale = np.max(abs(b))
        require(scale>0.,name)
        got[name] = count+a.size,max(delta,float(np.max(abs(a-b))/scale))

    seen = set()
    for row in pairs():
        for item in row:
            key = item.db,item.latitude,item.rows
            if key in seen:
                continue
            seen.add(key)
            state = channels(cfgs[item.name()])[0]
            require((state.n,state.j,state.u,state.m)==
                    (item.links()[0].count,len(item.links()),6,25),'array')
            for j,link in enumerate(item.links()):
                gt = array(link.protected)
                matrix = np.outer(gt,gt.conj())+mid(link.diffuse)*np.eye(state.n)
                challenge('protection',matrix,state.psi[j])
                for i,ray in enumerate(link.users):
                    incident = np.column_stack([array(u) for u in ray.incoming])
                    J = np.column_stack([array(u) for u in ray.cols[1:]])
                    V = mid(RV)*(incident@incident.conj().T)+mid(ray.white)*np.eye(state.n)
                    challenge('d',array(ray.cols[0]),state.d[j,i])
                    challenge('J',J,state.J[j,i])
                    challenge('U',incident,state.U[j,i])
                    challenge('V',V,state.cov[j,i])
            for i,terminal in enumerate(TERMINALS):
                challenge('g',[complex_mid(z) for z in terminal[4]],
                          np.r_[state.gd[i],state.g[i]])
                challenge('n',mid(terminal[5]),1+state.gv[i])
    require(len(seen)==10,'all layouts and Rician factors')
    return {k:dict(entries=n,relative=x) for k,(n,x) in got.items()}


def test():
    result = compare()
    ref = json.loads((HERE/'floating.json').read_bytes())
    require(set(result)==set(ref),'fields')
    for k,row in result.items():
        require(row['entries']==ref[k]['entries'] and row['relative']<1.e-5,k)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    test()
