"""Fix all MA restarts from geometry before accessing fast-channel samples."""
import argparse
from functools import lru_cache
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize, nnls

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
FULL = SOURCE / "fullgrid"
sys.path.insert(0,str(SOURCE))
from channels import lattice, require
from grids import bounds, objectives, sites, TIE
from accelerate import Criterion, Geometry, ACTIVE, DUAL, PRIMAL, CAP

LAYOUTS = 50
BANK = 256
NUM = 4
MODES = ("MRT","ZF")
SIZES = (4,6)
LATTICE = ("compact","wide")
BLIND, SCREEN, COARSE = (
    tuple(p+str(j) for j in range(1,NUM+1)) for p in ("blind","sample","coarse"))
STARTS = LATTICE+BLIND+SCREEN+COARSE
ENDPOINTS = STARTS+("grid","polish")
RANKED = LATTICE+SCREEN+COARSE
METHODS = dict(base=LATTICE,blind=LATTICE+BLIND,
               screen1=LATTICE+SCREEN[:1],screen4=LATTICE+SCREEN,
               coarse1=LATTICE+COARSE[:1],coarse4=LATTICE+COARSE,
               mixed=RANKED,dense=("grid",),polished=("polish",))


def load(path):
    return json.loads(path.read_bytes())


def prefix(n,mode):
    require(n in SIZES and mode in MODES,"study panel")
    return f"{n}-{mode.lower()}"


def geometry():
    data = load(SOURCE/"inputs"/"geometry.json")
    require(data["kind"]=="simulated-tts-ma","synthetic geometry")
    u,b = np.asarray(data["folded"]),np.asarray(data["gain"])
    require(u.shape==(100,7,2) and b.shape==(100,7) and np.min(b)>0.,"layout data")
    return u[:LAYOUTS],b[:LAYOUTS]


def dense_points(n):
    d = 18 if n==4 else 12
    q = load(FULL/f"sets-{n}-{d:02d}.json")
    require((q["n"],q["d"],q["layouts"])==(n,d,LAYOUTS),"dense reference")
    return q


def draw_bank(n,g):
    """Shared across beam policies, independent from both layout and scatter."""
    box,center = bounds(n)
    generator = np.random.Generator(np.random.PCG64([241005912,1919,n,g]))
    arrays = (2.*generator.random((4096,n,2))-1.)*box
    i,j = np.triu_indices(n,1)
    separation = ((arrays[:,i]-arrays[:,j])**2).sum(axis=2)
    valid = np.flatnonzero(separation.min(axis=1)>=.25)
    require(len(valid)>=BANK,"bounded feasible bank")
    return arrays[valid[:BANK]]+center,int(valid[BANK-1])+1


def orbit(points,d=4):
    """Translation and central inversion, matching the discrete search."""
    x = points//d
    y = points%d
    z = points-(x.min()*d+y.min())
    other = (np.ptp(x)*d+np.ptp(y))-z[::-1]
    return min(tuple(z),tuple(other))


@lru_cache(maxsize=2)
def coarse_bank(n):
    indices = np.array(list(combinations(range(16),n)))
    coords = sites(n,4)[indices]
    i,j = np.triu_indices(n,1)
    require(np.linalg.norm(coords[:,i]-coords[:,j],axis=2).min()>.5 and
            len(indices)==comb(16,n),"full coarse population")
    labels = {}
    groups = []
    for ix in indices:
        key = orbit(ix)
        groups.append(labels.setdefault(key,len(labels)))
    return indices,coords,np.array(groups)


def select4(coords,u,b,mode,groups=None):
    """At each step choose the earliest contender within the rate tolerance."""
    f = objectives(coords[None],u[None],b[None],mode)[0]
    require(np.isfinite(f).all(),"finite screen")
    picked = []
    if groups is None:
        groups = np.arange(len(f))
    for _ in range(NUM):
        first = int(np.argmax(f>=f.max()-TIE))
        require(np.isfinite(f[first]),"distinct starts")
        picked.append(first)
        f[groups==groups[first]] = -np.inf
    return picked


def seeds(n,g,mode,u,b,page):
    screen,last = draw_bank(n,g)
    indices,coarse,groups = coarse_bank(n)
    random_ids = select4(screen,u,b,mode)
    coarse_ids = select4(coarse,u,b,mode,groups)
    reference = page["rows"][g]
    require(reference["layout"]==g,"dense layout")
    winner = reference["python"][mode]
    grid = sites(n,page["d"])[winner["chosen"]]
    _,center = bounds(n)
    # Keep the exact centered lattices used by the two-start benchmark.
    starts = {"compact":lattice(n,.5),"wide":lattice(n,1.6)}
    starts.update(zip(BLIND,screen[:NUM]-center,strict=True))
    starts.update(zip(SCREEN,screen[random_ids]-center,strict=True))
    starts.update(zip(COARSE,coarse[coarse_ids]-center,strict=True))
    starts["grid"] = grid-center
    starts["polish"] = grid-center
    identifiers = dict(bank_prefix=last,screen=random_ids,coarse=indices[coarse_ids].tolist(),
                       grid=winner["chosen"])
    return starts,identifiers


def feasibility(shape,z):
    return float(min(shape.slack(z).min(),(shape.b-np.abs(z)).min()))


def certificate(shape,z,grad):
    """Multipliers for maximization with c(x)>=0 in the order distance, upper, lower."""
    slacks = np.r_[shape.slack(z),shape.b-z,shape.b+z]
    active = np.flatnonzero(slacks<=ACTIVE)
    J = np.vstack([shape.jac(z),-np.eye(z.size),np.eye(z.size)])
    multipliers = np.zeros_like(slacks)
    solved = True
    if len(active):
        try:
            multipliers[active] = nnls(J[active].T,-grad,maxiter=500)[0]
        except RuntimeError:
            solved = False
    ids = np.flatnonzero(multipliers>0.)
    station = float(np.max(abs(grad+J.T@multipliers)))
    comp = float(np.max(abs(multipliers*slacks)))
    return dict(slack=float(slacks.min()),station=station,complement=comp,
                multiplier_indices=ids.tolist(),multipliers=multipliers[ids].tolist(),
                nnls=solved)


def order(t):
    # A 1e-9-wavelength bin makes the sensitivity check insensitive to
    # last-bit motion of coordinate ties. Always score the original positions.
    bins = np.floor(t*1.e9+.5)
    return np.lexsort((bins[:,1],bins[:,0])).tolist()


def solve(function,shape,start,center,move,trace):
    z0 = np.array(start,dtype=float).reshape(-1)
    require(feasibility(shape,z0)>=-PRIMAL,"initial feasibility")
    f0,_ = function(z0)
    history = [(f0,feasibility(shape,z0))]
    def observe(z):
        history.append((function(z)[0],feasibility(shape,z)))
    def loss(z):
        value,grad = function(z)
        return -value,-grad
    if move:
        run = minimize(loss,z0,method="SLSQP",jac=True,bounds=shape.bounds,
            constraints=[dict(type="ineq",fun=shape.slack,jac=shape.jac)],
            callback=observe,options=dict(maxiter=CAP,ftol=1.e-12))
        final = run.x
        status,nit,calls,jac = map(int,(run.status,run.nit,run.nfev,run.njev))
    else:
        final = z0
        status,nit,calls,jac = -1,0,0,0
    require(np.isfinite(final).all(),"solver output")
    value,_ = function(final)
    final_gap = feasibility(shape,final)
    keep = bool(final_gap>=-PRIMAL and value>=f0)
    z = final if keep else z0
    f,gradient = function(z)
    verify = certificate(shape,z,gradient)
    require(verify["slack"]>=-PRIMAL and f>=f0-1.e-10,"feasible retained objective")
    met = bool(move and status==0 and nit<CAP and keep and verify["nnls"] and
               max(verify["station"],verify["complement"])<=DUAL)
    h,s = np.asarray(history).T
    require(np.isfinite(h).all() and np.isfinite(s).all(),"finite callback record")
    change = np.diff(h)
    feasible_changes = np.diff(h[s>=-PRIMAL])
    track = dict(callbacks=len(history)-1,
                 decreases=int((change < -1.e-9).sum()),
                 largest_drop=float(-min(0.,change.min(initial=0.))),
                 infeasible=int((s < -PRIMAL).sum()),
                 feasible_decreases=int((feasible_changes < -1.e-9).sum()),
                 worst_slack=float(s.min()))
    if trace:
        track["history"] = [list(entry) for entry in history]
    position = z.reshape(shape.n,2)+center
    record = dict(position=position.tolist(),order=order(position),
                  initial=f0,returned=value,return_slack=final_gap,stat=f,
                  status=status,steps=nit,calls=calls,jac_calls=jac,
                  kept=keep,limit=nit>=CAP,passed=met,
                  audit=verify,trials=track)
    if not keep:
        record["rejected"] = (final.reshape(shape.n,2)+center).tolist()
    return record


def picks(items):
    # Preserve the previously released two-start choice, including its
    # tie convention. Extend that solution only on a strict improvement.
    result = {}
    for name,keys in METHODS.items():
        if len(keys)==1:
            best = keys[0]
        else:
            best = max(keys[:2],key=lambda k:items[k]["stat"])
            for k in keys[2:]:
                if items[k]["stat"]>items[best]["stat"]+TIE:
                    best = k
        result[name] = best
    return result


def decide(n,g,mode,u,b,page):
    box,center = bounds(n)
    shape = Geometry(n,box)
    criterion = Criterion(mode,n,u,b,100.,1.)
    initial,source = seeds(n,g,mode,u,b,page)
    solved = {}
    items = {}
    reused = {}
    for name,start in initial.items():
        use = name!="grid"
        key = (use,start.tobytes())
        if key in solved:
            previous = solved[key]
            items[name] = items[previous]
            reused[name] = previous
        else:
            result = solve(criterion,shape,start,center,use,g==0)
            solved[key] = name
            items[name] = result
    require(tuple(items)==ENDPOINTS,"endpoint order")
    positions = np.asarray([items[k]["position"] for k in ENDPOINTS])
    direct = objectives(positions[None],u[None],b[None],mode)[0]
    delta = np.max(abs(direct-[items[k]["stat"] for k in ENDPOINTS]))
    require(delta<1.e-8,"independent objectives")
    ref = page["rows"][g]["python"][mode]
    require(abs(items["grid"]["stat"]-ref["maximum"])<1.e-8,"matched dense design")
    chosen = picks(items)
    return dict(layout=g,source=source,items=items,selection=chosen,reused=reused,
                max_stat_error=float(delta))


def panel(n,mode,layouts):
    u,b = geometry()
    dense = dense_points(n)
    rows = [decide(n,g,mode,u[g,:n-1],b[g,:n-1],dense) for g in layouts]
    return dict(n=n,mode=mode,d=dense["d"],bank=BANK,coarse=comb(16,n),
                dense=dense["total"],rows=rows)


def pages(n,mode):
    record = panel(n,mode,range(LAYOUTS))
    for start in (0,25):
        yield f"design-{prefix(n,mode)}-{start:02d}",dict(record,start=start,
                                             rows=record["rows"][start:start+25])


def read_design(n,mode):
    rows = []
    for start in (0,25):
        group = load(HERE/f"design-{prefix(n,mode)}-{start:02d}.json")
        require((group["n"],group["mode"],group["start"])==(n,mode,start),"design file")
        rows.extend(group["rows"])
    require([r["layout"] for r in rows]==list(range(LAYOUTS)),"layout order")
    return rows


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("n",type=int,choices=SIZES)
    cli.add_argument("mode",choices=MODES)
    cli.add_argument("--layouts",nargs="+",type=int,choices=range(LAYOUTS),
                     default=list(range(LAYOUTS)))
    opt = cli.parse_args()
    old = read_design(opt.n,opt.mode)
    rebuilt = panel(opt.n,opt.mode,opt.layouts)
    for r in rebuilt["rows"]:
        g = r["layout"]
        require(r["source"]==old[g]["source"],"screening sources")
        for name,k in r["selection"].items():
            score = r["items"][k]["stat"]
            ref = old[g]["items"][old[g]["selection"][name]]["stat"]
            print(g,name,k,"statistical score",round(score,9),
                  "change from record",format(score-ref,".3g"))
