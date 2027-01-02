"""A common passive panel mount for four possible LEO directions.

A small convex dual yields a verifiable angular factor. It neither
optimizes transmit powers nor assumes a particular SINR objective.
"""
import itertools
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
PROP=HERE.parent/'propagation'
sys.path.insert(0,str(PROP))
from propagate import layout,offsets,increments,fields,location,need,unit,phase

LAT=(-2.5,0.,1.25,2.5)
# All four non-default orientations/patterns are optional controls.
PROFILES={
    'front':(False,1),    # same mounting as the main figure, cosine power
    'rotated':(True,0),   # changed geometry, no directional loss
    'tilted':(True,1),    # changed geometry and cosine power
    'narrow':(True,3),    # changed geometry, steeper power pattern
}
SITES=np.array([location(lat,100.,550000.)for lat in LAT])


def mixtures(u,S):
    """Stationary points on the faces of a 3-D convex hull."""
    basis=np.eye(len(S))
    yield from basis
    for i,j in itertools.combinations(range(len(S)),2):
        a=S[i]
        h=S[j]-a
        slope=lambda t: h@(u+unit(a+t*h))
        if slope(0.)<0.<slope(1.):
            t=brentq(slope,0.,1.,xtol=1.e-15)
            yield (1.-t)*basis[i]+t*basis[j]
    for i,j,k in itertools.combinations(range(len(S)),3):
        a=S[i]
        B=np.column_stack((S[j]-a,S[k]-a))
        v=np.cross(*B.T)
        if np.linalg.norm(v)<1.e-12:
            continue
        v=unit(v)
        # At a stationary interior mixture, u + d / ||d|| is normal
        # to this triangle. The reflected ray is the nonzero solution.
        ray=2.*(v@u)*v-u
        if abs(v@ray)<1.e-12:
            continue
        scale=(v@a)/(v@ray)
        if scale<=0.:
            continue
        b,c=np.linalg.lstsq(B,scale*ray-a,rcond=None)[0]
        z=(1.-b-c)*basis[i]+b*basis[j]+c*basis[k]
        if z.min()>=-1.e-12:
            z=np.maximum(z,0.)
            yield z/z.sum()


def robust(u,S):
    """Maximize min_j (n.u)_+ (n.s_j)_+ for unit vectors in this geometry."""
    need(u.shape==(3,)and S.shape[1:]==(3,) and (S@u).min()>0.
         and abs(np.linalg.norm(u)-1.)<1.e-12 and
         max(abs(np.linalg.norm(S,axis=1)-1.))<1.e-12,'front-facing unit rays')
    objective=lambda d:.5*(u@d+np.linalg.norm(d))
    w=min(mixtures(u,S),key=lambda p:objective(p@S))
    d=w@S
    n=unit(u+unit(d))
    gain=(n@u)*(S@n)
    upper=objective(d)
    need(min(w)>=0. and abs(sum(w)-1.)<1.e-12 and min(gain)>0. and
         abs(upper-min(gain))<1.e-11,'common-normal primal/dual pair')
    return n,w,gain,float(upper)


def directions(g,i):
    p=g.ris[i]
    u=unit(g.user[i]-p)
    S=np.array([unit(x-p) for x in SITES])
    n,w,gain,bound=robust(u,S)
    return u,S,n,w,gain,bound


def power_factor(n,u,s,exponent):
    ci,co=n@unit(s),n@unit(u)
    need(min(ci,co)>0.,'all rays in front')
    return (ci*co)**exponent


def mount(cfg,profile):
    tilt,exponent=PROFILES[profile]
    g=layout(cfg,'sphere')
    raw,_=fields(cfg,'sphere')
    rotation=np.empty_like(raw['r'])
    for i,p in enumerate(g.ris):
        u,_,best,_,_,_=directions(g,i)
        normal=best if tilt else u
        delta=offsets(normal,[0,0,1],(5,cfg.cells//5),1.)
        out=g.user[i]-p
        # Undo total terminal-leg phase increment when drawing every
        # initial command, including the now nonzero linear part.
        tangent,curvature=increments(out,-delta)
        step=phase(tangent+curvature)
        raw['r'][i]=phase(np.linalg.norm(out))*step
        rotation[i]=step.conj()
        for j,s in enumerate(g.leo):
            raw['b'][j,i]=phase(-delta@unit(s-p))
            raw['gain']['nr'][j,i]*=power_factor(normal,out,s-p,exponent)
        v=g.geo-p
        raw['gr'][i]=phase(np.linalg.norm(v))*phase(-delta@unit(v))
        raw['gain']['gr'][i]*=power_factor(normal,out,v,exponent)
    return raw,rotation
