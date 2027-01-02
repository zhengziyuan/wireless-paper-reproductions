"""Evaluate grid designs on paired original and fresh scattering.

The primary order is fixed by increasing site index. Every comparison
uses the same 10 + 1,000 channel draws for a given layout.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.io import savemat
from fullgrid_search import (SOURCE, HERE, MODES, NOISE, LAYOUTS, case_file,
                             divisions, spacings, relation)
from channels import load_bank, lattice, population, require
from archive import inspect_feasible, score
from grids import bounds, sites, objectives

CONTROL = ("source","refined","fixed","wide")
PRIMARY = ("grid",)
DRAWS = 1010


def read(path):
    return json.loads(path.read_bytes())


def write_exchange(path,entries):
    with path.open("xb") as stream:
        savemat(stream,entries,appendmat=False,do_compression=False,oned_as="column")


def fresh_fields(folder):
    """Provide a common independent PCG64 scatter bank for MATLAB verification."""
    bank = load_bank()
    folder.mkdir(exist_ok=True)
    paths = []
    for a in range(0,LAYOUTS,10):
        z = population(bank,6,5,range(a,a+10),fresh=1000)[2]
        require(z.shape==(10,1000,6,5),"fresh channel shape")
        path = folder/f"fresh-{a:02d}.mat"
        write_exchange(path,dict(first=a,fields=z))
        paths.append(path)
    return paths


def grid_points(grid,indices,n,d):
    ids = np.asarray(indices,int)
    require(ids.shape==(LAYOUTS,n) and ids.min()>=0 and ids.max()<d*d,"site indices")
    i,j = np.triu_indices(n,1)
    valid = spacings(n,d)
    require(valid[ids[:,i],ids[:,j]].all(),"integer spacing")
    return grid[ids]


def rates(tables,n,mode,state):
    """Deduplicate only identical ordered arrays at the very same layout."""
    u,b,z = state
    extent,center = bounds(n)
    mapping = {}
    coords,geometry = [],[]
    by_name = {}
    out = {}
    for name,t in tables.items():
        require(t.shape==(LAYOUTS,n,2),"ordered terminal arrays")
        distance,wall = inspect_feasible(t-center,extent,.5,1.e-8)
        objective = objectives(t[:,None],u,b,mode)[:,0]
        out[name] = dict(stat=objective.tolist(),distance=distance,wall=wall)
        indices = []
        for g,p in enumerate(t):
            key = (g,p.tobytes())
            if key not in mapping:
                mapping[key] = len(coords)
                coords.append(p)
                geometry.append(g)
            indices.append(mapping[key])
        by_name[name] = indices
    coords = np.asarray(coords)
    geometry = np.asarray(geometry)
    values = np.empty((len(coords),DRAWS))
    power = leak = 0.
    for a in range(0,len(coords),8):
        sl = slice(a,a+8)
        ix = geometry[sl]
        y,w,f = score(coords[sl],u[ix],b[ix],z[ix],100.,1.,mode)
        require(y.shape==(len(ix),DRAWS) and y.min()>=0.,"all physical draws")
        values[sl] = y
        power,leak = max(power,w),max(leak,f)
    blocks = {}
    for name,index in by_name.items():
        actual = values[index]
        train = actual[:,:10]
        fresh = actual[:,10:]
        out[name].update(original=train.mean(axis=1).tolist(),fresh=fresh.mean(axis=1).tolist(),
             conditional_se=float(np.sqrt(fresh.var(axis=1,ddof=1).mean()/(LAYOUTS*1000))))
        blocks[name] = actual
    check = dict(ordered_arrays=len(coords),power_error=power,
                 leakage_amplitude=leak/np.sqrt(NOISE))
    return dict(check=check,methods=out),blocks


def baseline(n,mode,prior,history):
    def tile(pitch):
        return np.broadcast_to(lattice(n,pitch),(LAYOUTS,n,2)).copy()
    return dict(source=np.asarray(history[mode]["positions"]),
                refined=np.asarray(prior[mode]["continuous"]),fixed=tile(.5),wide=tile(1.6))


def plans(n,d,mode,items,prior,ordered):
    g = sites(n,d)
    def recover(tag,field):
        rows = [r[tag][mode][field] for r in items["rows"]]
        require(all(v==sorted(set(v)) for v in rows),"canonical order")
        return grid_points(g,rows,n,d)
    old = prior[mode]["rows"][d-3]
    require(old["D"]==d and bool(old["exact"])==(d<=4),"prior method")
    local = np.asarray(old["index"])
    q = dict(grid=recover("python","chosen"),native=recover("matlab","chosen"),
             frozen=recover("python","strict"),frozen_native=recover("matlab","strict"),
             prior=grid_points(g,local,n,d),sorted_prior=grid_points(g,np.sort(local,axis=1),n,d))
    q["reversed"] = q["grid"][:,::-1].copy()
    if d==3:
        entry = [r[mode]["index"] for r in ordered["layouts"]]
        q["permuted"] = grid_points(g,[v[1] for v in entry],n,d)
        q["oracle"] = grid_points(g,[v[2] for v in entry],n,d)
        require(np.array_equal(local,[v[0] for v in entry]),"archived ordered baseline")
        require(np.array_equal(local,np.sort([v[1] for v in entry],axis=1)),
                "permutation of same theoretical set")
    return q


def validate(n,d,mode,items,values,prior,ordered):
    y = values["methods"]
    old = prior[mode]["rows"][d-3]
    def tiny(a,b,why):
        require(np.max(abs(np.asarray(a)-np.asarray(b)))<1.e-7,why)
    tiny(y["prior"]["original"],old["mean"],"original local scores")
    tiny(y["prior"]["stat"],old["objective"],"original local objective")
    tiny(y["sorted_prior"]["stat"],y["prior"]["stat"],"order invariance")
    tiny(y["reversed"]["stat"],y["grid"]["stat"],"reverse order invariance")
    for label,source in (("grid","python"),("native","matlab"),
                         ("frozen","python"),("frozen_native","matlab")):
        aim = [r[source][mode]["maximum"] for r in items["rows"]]
        tiny(y[label]["stat"],aim,"deployed statistical maximum")
    cost = np.array(y["grid"]["stat"])-old["objective"]
    require(cost.min()>-1.e-8,"dominates prior local statistical objective")
    if d<=4:
        tiny(y["grid"]["stat"],old["objective"],"coarse enumeration")
    if d==3:
        rows = ordered["layouts"]
        for k,name in enumerate(("prior","permuted","oracle")):
            tiny(y[name]["original"],[r[mode]["train"][k] for r in rows],"training recovery")
            tiny(y[name]["fresh"],[r[mode]["validation"][k] for r in rows],"out-of-sample recovery")


def refresh(n):
    bank = load_bank()
    u,b,z = population(bank,n,n-1,range(LAYOUTS))
    other = population(bank,n,n-1,range(LAYOUTS),fresh=1000)[2]
    fresh = population(bank,6,5,range(LAYOUTS),fresh=1000)[2]
    require(np.array_equal(fresh[:,:,:n,:n-1],other),"nested fresh scatter slices")
    require(not np.array_equal(z,other[:,:10]),"new scatter")
    return u,b,np.concatenate([z,other],axis=1)


def study(n,points=None,folder=None):
    if points is None:
        points = list(divisions(n))
    if folder is not None:
        folder.mkdir(exist_ok=True)
    state = refresh(n)
    prior = read(SOURCE/"grid"/f"n{n}.json")
    history = read(SOURCE/"grid"/"continuous.json")[str(n)]
    ordered = read(SOURCE/"grid"/f"finite-{n}.json")
    require(ordered["validation"]==1000 and len(ordered["layouts"])==LAYOUTS,"ordered control")
    result = {}
    for d in [0,*points]:
        items = read(case_file(n,d)) if d else None
        if items:
            require([r["layout"] for r in items["rows"]]==list(range(LAYOUTS)) and
                    (items["n"],items["d"])==(n,d),"matching grid and geometry")
        detail = dict(n=n,d=d)
        export = {}
        for mode in MODES:
            if d:
                designs = plans(n,d,mode,items,prior,ordered)
            else:
                designs = baseline(n,mode,prior,history)
            raw,x = rates(designs,n,mode,state)
            detail[mode] = raw
            if d:
                validate(n,d,mode,items,raw,prior,ordered)
                current = items["rows"]
                raw["tie_changes"] = sum(r["python"][mode]["chosen"]!=r["matlab"][mode]["chosen"]
                                         for r in current)
                raw["coarse_changes"] = sum(r["python"][mode]["chosen"]!=a
                     for r,a in zip(current,prior[mode]["rows"][d-3]["index"],strict=True)) if d<=4 else None
                raw["relations"] = [relation(r["python"][mode]["strict"],r["matlab"][mode]["strict"],d)
                                     for r in current]
                keys = PRIMARY
            else:
                for label,row in (("source",history[mode]),("refined",prior[mode])):
                    observed = np.asarray(raw["methods"][label]["original"])
                    require(np.max(abs(observed-row["mean"]))<1.e-7,"continuous control")
                keys = CONTROL
            for name in keys:
                export[mode+"_"+name] = x[name]
        if folder is not None:
            write_exchange(folder/f"rates-{n}-{d:02d}.mat",export)
        result[f"rates-{n}-{d:02d}"] = detail
    return result


def same_scores(values):
    for name,row in values.items():
        known = read(HERE/(name+".json"))
        for mode in MODES:
            data = row[mode]["methods"]
            require(data.keys()==known[mode]["methods"].keys(),"design names")
            for key,t in data.items():
                for metric in ("stat","fresh","original"):
                    delta = np.array(t[metric])-known[mode]["methods"][key][metric]
                    require(abs(delta).max()<1.e-7,"rate replay")
        print(name,"verified")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n",type=int,nargs="+",choices=(4,6),default=[4,6])
    p.add_argument("--points",type=int,nargs="+")
    p.add_argument("--export",type=Path)
    opt = p.parse_args()
    if opt.export is not None:
        fresh_fields(opt.export)
    for n in opt.n:
        if opt.points:
            require(all(d in divisions(n) for d in opt.points),"requested points")
        same_scores(study(n,opt.points,opt.export))

