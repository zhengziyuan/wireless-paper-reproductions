"""Contact equations for endpoints where the finite barrier is consequential.

The first-order and trust-region results remain unchanged. Candidate choices
are fixed by the slow criterion and explicit feasibility and residual tests.
"""
from __future__ import annotations

import json
import numpy as np
from scipy.optimize import root, minimize, Bounds, LinearConstraint, nnls

from channels import HERE, load_bank, population, require
from archive import region, score
from accelerate import Criterion, Geometry, PRIMAL, DUAL
from curvature import mrt_hessian
from metrics import interval


def faces(geo,z):
    I = np.eye(len(z))
    return np.r_[geo.slack(z),geo.b-z,geo.b+z], np.r_[geo.jac(z),-I,I]


def contacts(f,geo,p,cut):
    """Solve the active constraints and stationarity simultaneously."""
    dim = len(p)
    slacks,A = faces(geo,p)
    active = set(np.flatnonzero(slacks<cut).tolist())
    visited = set()
    count = 0
    z = p.copy()
    for _ in range(2*dim):
        ids = sorted(active)
        if tuple(ids) in visited:
            return z,count,False
        visited.add(tuple(ids))
        B = faces(geo,z)[1][ids]
        lam = nnls(B.T,-f(z)[1],maxiter=300)[0] if ids else np.zeros(0)
        def residual(x):
            s,R = faces(geo,x[:dim])
            return np.r_[f(x[:dim])[1]+R[ids].T@x[dim:],s[ids]]
        def jacobian(x):
            R = faces(geo,x[:dim])[1][ids]
            h = mrt_hessian(f,x[:dim])
            all_weights = np.zeros(len(slacks))
            all_weights[ids] = x[dim:]
            D = geo.matrix
            curvature = 2*(D.T*all_weights[:len(D)])@D
            h += np.kron(curvature,np.eye(2))
            return np.block([[h,R.T],[R,np.zeros((len(ids),len(ids)))]])
        q = root(residual,np.r_[z,lam],jac=jacobian,method="lm",
                 options=dict(maxiter=400,gtol=1e-13,xtol=1e-13,ftol=1e-13))
        count += q.nfev
        if not np.isfinite(q.x).all():
            return z,count,False
        z = q.x[:dim]
        multipliers = q.x[dim:]
        s,_ = faces(geo,z)
        if s.min() < -PRIMAL and int(s.argmin()) not in active:
            active.add(int(s.argmin()))
        elif len(ids) and multipliers.min() < -1.e-8:
            active.remove(ids[multipliers.argmin()])
        else:
            return z,count,bool(q.success)
    return z,count,False


def wall_candidate(f,geo,t):
    """On opposite walls, same-row order makes the hard spacing linear."""
    n = f.n
    X,Y = geo.box
    group = np.sign(t[:,1])
    if np.any(group==0.) or 2*Y<.5:
        return None
    E = np.eye(n)
    bounds = []
    x = t[:,0].copy()
    for sign in (-1.,1.):
        ids = np.flatnonzero(group==sign)
        if not len(ids):
            continue
        ids = ids[np.argsort(x[ids])]
        if (len(ids)-1)*.5>2*X:
            return None
        if len(ids)>1:
            bounds.extend(list(np.diff(E[ids],axis=0)))
            if np.diff(x[ids]).min()<.5-1.e-9:
                x[ids] = np.linspace(-X,X,len(ids))
    def objective(u):
        value,g = f(np.stack([u,Y*group],axis=1))
        return -value,-g[::2]
    solution = minimize(objective,x,method="SLSQP",jac=True,bounds=Bounds(-X,X),
                        constraints=[LinearConstraint(np.array(bounds),.5,np.inf)],
                        options=dict(maxiter=1000,ftol=1e-13))
    return np.stack([solution.x,Y*group],axis=1).ravel()


def postprocess(refined,second,bank):
    key,mode,g = (second[k] for k in ("key","mode","layout"))
    require(not second["certified"] and mode=="MRT" and key==refined["key"],"selection")
    n,m,k,p,a = (refined["setup"][q] for q in ("n","m","kappa","power","aperture"))
    u,b,z = population(bank,n,m,[g])
    f = Criterion(mode,n,u[0],b[0],k,p)
    geo = Geometry(n,region(n,a))
    first = np.asarray(refined[mode]["positions"][g])
    initial = refined[mode]["objective"][g]
    seeds = {"original":first.ravel(),"interior":np.asarray(second["variable"]).ravel()}
    w = wall_candidate(f,geo,first)
    if w is not None:
        seeds["walls"] = w
    tried = []
    choices = []
    for name,x in seeds.items():
        masks = set()
        for cut in (1.e-7,1.e-5,1.e-3,1.e-2,2.5e-2):
            edges = tuple(np.flatnonzero(faces(geo,x)[0] < cut).tolist())
            if edges in masks:
                continue
            masks.add(edges)
            point,evaluations,ok = contacts(f,geo,x,cut)
            value,gradient = f(point)
            slack,grad,comp = geo.residuals(point,gradient)
            certified = bool(ok and slack>=-PRIMAL and max(grad,comp)<=DUAL and
                             value>=initial-1.e-9 and np.isfinite(value))
            if certified:
                choices.append((value,len(tried),point))
            tried.append(dict(start=name,cut=cut,contacts=len(edges),score=value,
                              calls=int(evaluations),success=ok,slack=slack,
                              residual=grad,complementarity=comp,certified=certified))
    result = dict(key=key,mode=mode,layout=g,initial=initial,trials=tried,certified=bool(choices))
    if choices:
        value,j,t = max(choices,key=lambda q:q[0])
        t = t.reshape(1,n,2)
        actual = float(score(t,u,b,z,k,p,mode)[0].mean())
        result.update(objective=value,rate=actual,variable=t[0].tolist(),selected=j)
    return result


def run(root=HERE):
    bank = load_bank(root)
    entries = json.loads((root/"second_stage.json").read_bytes())["rows"]
    rows = []
    for item in entries:
        if item["certified"]:
            continue
        data = json.loads((root/"refined"/(item["key"]+".json")).read_bytes())
        rows.append(postprocess(data,item,bank))
    return dict(rows=rows)


def final_selection(root=HERE):
    """Overlay approved changes. Preserve the original results on disk."""
    records = {}
    for stem in ("second_stage","contacts"):
        data = json.loads((root/(stem+".json")).read_bytes())
        for row in data["rows"]:
            key,mode,i = row["key"],row["mode"],row["layout"]
            if row["certified"]:
                target = records.setdefault((key,mode),{})
                require(i not in target,"unique position correction")
                target[i] = row
    return records


if __name__=="__main__":
    q = run()
    for r in q["rows"]:
        print(r["key"],r["layout"],r["certified"],r.get("rate"))
