"""Independent post-selection checks. Never feeds a score back into a solver."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from channels import HERE, require, load_bank, from_pair, population, lattice
from archive import inspect_feasible, region, bm
from accelerate import Criterion, Geometry, PRIMAL, DUAL
from grids import sites, bounds
from metrics import interval
from recheck import direct, scalar_rates, validate_terminal


def read(root, folder, key):
    return json.loads((root/folder/(key+".json")).read_bytes())


def check_beam(root, key, bank, setup):
    n, m, k, p = [setup[v] for v in ("n", "m", "kappa", "power")]
    u, b, z = population(bank, n, m, [0])
    h = direct(lattice(n,.5)[None], u, b, z, k)[0]
    defect = 0.
    excess = 0.
    count = 0
    def one(w, reference):
        nonlocal defect, excess, count
        require(w.shape == (10,n,m), "fixed beam shape")
        e = np.max(np.sum(abs(w)**2, axis=(1,2)))-p
        received = h.conj().swapaxes(1,2)@w
        i = np.arange(m)
        target = abs(received[:, i, i])**2
        received[:, i, i] = 0.
        obs = np.log2(1+target/(1+np.sum(abs(received)**2, axis=2))).sum(axis=1)
        defect = max(defect, float(abs(obs.mean()-reference)))
        excess = max(excess, float(e))
        count += len(w)
    if (root/"beam-qt"/(key+".json")).exists():
        qt = read(root,"beam-qt",key)
        one(from_pair(qt["witness"]),qt["mean"][0])
        require(qt["log"]["support"] <= 2e-7 and
                min(np.array(qt["mean"])-qt["lower"]) >= -1e-8, "full QT bound")
    if (root/"beams"/(key+".json")).exists():
        fast = read(root,"beams",key)
        for mode in ("MRT","OPT"):
            w = from_pair(fast["witness"][mode])
            one(w,fast[mode]["mean"][0])
            require(sum(fast[mode]["checks"]["selected"]) == 500, "beam selection")
            if mode == "MRT":
                coefficient = (h.conj()*w).sum(axis=1)/np.sum(abs(h)**2, axis=1)
                require(np.max(abs(h*coefficient[:, None]-w)) < 1e-8, "beam direction")
    require(defect < 1e-8 and excess < 1e-9, "fixed beam power or rate")
    return dict(errors=defect, excess=excess, samples=count)


def check_refined(point, source, bank):
    cfg = source["setup"]
    n, m, k, p, a = [cfg[v] for v in ("n", "m", "kappa", "power", "aperture")]
    u, b, z = population(bank, n, m, range(50))
    region_box = region(n, a)
    geo = Geometry(n, region_box)
    out = {}
    for mode in ("MRT","ZF"):
        values = point[mode]
        target = np.asarray(values["objective"])
        old = np.asarray(source[mode]["objective"])
        require(np.min(target-old) >= -1e-8 and len(target) == 50, "retention")
        data = np.array(values["positions"])
        d, wall = inspect_feasible(data, region_box, eps=2*PRIMAL)
        resulting = scalar_rates(direct(data,u,b,z,k),p)[mode].mean(axis=1)
        err = float(abs(resulting-values["mean"]).max())
        f = bm.stats_mrt if mode == "MRT" else bm.stats_zf
        error = float(abs(f(data,None,u,b*p,k)-target).max())
        for j in range(50):
            fn = Criterion(mode,n,u[j],b[j],k,p)
            val, grad = fn(data[j].ravel())
            slack, residual, cs = geo.residuals(data[j].ravel(),grad)
            require(abs(val-target[j]) < 1e-8 and slack >= -PRIMAL, "position")
            require(abs(values["residual"][j]-max(residual,cs)) < 5e-7, "KKT replay")
            if values["passed"][j]:
                require(max(residual,cs) <= DUAL+5e-7, "KKT acceptance")
        require(err < 1e-7 and error < 1e-8, "updated criterion or receiver")
        out[mode] = dict(physical_error=err, objective_error=error, spacing=d, wall=wall,
                         passed=sum(values["passed"]), total=50)
    return out


def grid_verify(q, bank, root=HERE):
    n = q["n"]
    u, b, z = population(bank, n, n-1, range(50))
    box, center = bounds(n)
    count = 0
    error = 0.
    obj_error = 0.
    continuous = json.loads((root/"grid"/"continuous.json").read_bytes())[str(n)]
    for mode in ("MRT","ZF"):
        result = q[mode]
        call = bm.stats_mrt if mode == "MRT" else bm.stats_zf
        old = continuous[mode]
        t = np.asarray(old["positions"])
        inspect_feasible(t-center,box)
        ref = scalar_rates(direct(t,u,b,z,100.),1.)[mode]
        error = max(error,float(abs(ref.mean(axis=1)-old["mean"]).max()))
        obj_error = max(obj_error,float(abs(call(t,None,u,b,100.)-old["objective"]).max()))
        require(np.max(old["relative"])<5e-5 and min(old["first"])>=1,"continuous stop")
        count += ref.size
        values = {}
        for r in result["rows"]:
            D = r["D"]
            t = sites(n,D)[np.asarray(r["index"])]
            inspect_feasible(t-center,box)
            rate = scalar_rates(direct(t,u,b,z,100.),1.)[mode]
            err = np.max(abs(rate.mean(axis=1)-r["mean"]))
            error = max(error,float(err))
            design = call(t,None,u,b,100.)
            obj_error = max(obj_error,float(abs(design-r["objective"]).max()))
            for prev, x in values.items():
                if (D-1)%(prev-1) == 0:
                    require((design-x).min() >= -1e-8, "nested grid order")
            values[D] = design
            if r["exact"]:
                require(D <= 4 and r["checks"]["tested"] >= 84, "enumerated population")
            else:
                require(np.min(design-r["checks"]["initial"]) >= -1e-8, "local improvement")
            count += rate.size
        t = np.array(result["continuous"])
        inspect_feasible(t-center,box,eps=1e-8)
        rate = scalar_rates(direct(t,u,b,z,100.),1.)[mode]
        error = max(error,float(abs(rate.mean(axis=1)-result["mean"]).max()))
        count += rate.size
    require(error < 1e-7 and obj_error < 1e-8, "grid validation")
    return dict(max_rate_error=error,max_objective_error=obj_error,count=count)


def check_resampling(root,bank):
    """Replay all held-out rates and the two 30 dBm fresh-fading controls."""
    count = 0
    error = 0.
    designs = 0
    for path in sorted((root/"heldout").glob("*.json")):
        sample = json.loads(path.read_bytes())
        key = path.stem
        source = read(root,"results",key)
        refined = read(root,"refined",key)
        cfg = source["setup"]
        n,m,k,p,a = (cfg[q] for q in ("n","m","kappa","power","aperture"))
        for model in ("folded","xy"):
            data = sample[model]
            require(data["ids"]==list(range(50,100)) and data["draws"]==1000,
                    "disjoint held-out population")
            for mode in ("MRT","ZF"):
                t = np.asarray(data[mode]["positions"])
                inspect_feasible(t,region(n,a),eps=2*PRIMAL)
                require(all(data[mode]["passed"]), "hold-out stationarity")
                designs += len(t)
            for start in range(0,50,5):
                s = slice(start,start+5)
                u,b,z = population(bank,n,m,range(50+start,55+start),model,1000)
                for label,pitch in (("fixed",.5),("initial",2.)):
                    positions = np.tile(lattice(n,pitch),(5,1,1))
                    pair = scalar_rates(direct(positions,u,b,z,k),p)
                    for mode in ("MRT","ZF"):
                        delta = pair[mode].mean(axis=1)-data[mode][label][s]
                        error = max(error,float(abs(delta).max()))
                        count += pair[mode].size
                for mode in ("MRT","ZF"):
                    t = np.asarray(data[mode]["positions"])[s]
                    values = scalar_rates(direct(t,u,b,z,k),p)[mode]
                    error = max(error,float(abs(values.mean(axis=1)-data[mode]["mean"][s]).max()))
                    count += values.size
        if key in ("p-100-30","p-6-30"):
            fresh = read(root,"fresh",key)
            for start in range(0,50,5):
                s = slice(start,start+5)
                u,b,z = population(bank,n,m,range(start,start+5),fresh=1000)
                for mode in ("MRT","ZF"):
                    for label,target in (("historical",source),("corrected",refined),("fixed",None)):
                        t = (np.tile(lattice(n,.5),(5,1,1)) if target is None else
                             np.asarray(target[mode]["positions"])[s])
                        results = scalar_rates(direct(t,u,b,z,k),p)[mode]
                        delta = results.mean(axis=1)-fresh[mode]["means"][label][s]
                        error = max(error,float(abs(delta).max()))
                        count += results.size
    require(error<1e-7 and designs==1200 and count==4200000, "new fading replay")
    return dict(samples=count,checked_designs=designs,rate_error=error)


def check_ordered(root,bank,n):
    record = read(root,"grid",f"finite-{n}")
    designs = read(root,"grid",f"n{n}")
    grid = sites(n,3)
    require(record["count"]==(3024 if n==4 else 60480) and record["validation"]==1000,
            "ordered placements")
    require([x["layout"] for x in record["layouts"]]==list(range(50)), "ordered layouts")
    err = 0.
    count = 0
    for i,item in enumerate(record["layouts"]):
        for fresh,label in ((0,"train"),(1000,"validation")):
            u,b,z = [np.repeat(x,3,axis=0) for x in population(bank,n,n-1,[i],fresh=fresh)]
            for method in ("MRT","ZF"):
                idx = np.asarray(item[method]["index"])
                require(idx.shape==(3,n) and idx.min()>=0 and idx.max()<9 and
                        np.diff(np.sort(idx,axis=1),axis=1).min()>0, "placement indices")
                reference = designs[method]["rows"][0]["index"][i]
                require(np.array_equal(idx[0],reference) and
                        np.array_equal(idx[0],np.sort(idx[1])), "slow set and permutation")
                values = scalar_rates(direct(grid[idx],u,b,z,100.),1.)[method]
                mean = values.mean(axis=1)
                err = max(err,float(abs(mean-item[method][label]).max()))
                if not fresh:
                    require(np.diff(mean).min()>-1.e-7, "selection by training rate")
                count += values.size
    require(err<1.e-7 and count==303000,"ordered endpoint check")
    return dict(samples=count,rate_error=err)


def check_second_order(root,bank):
    from contacts import final_selection
    rows = json.loads((root/"second_stage.json").read_bytes())["rows"]
    approved = final_selection(root)
    missing = {}
    for path in (root/"refined").glob("*.json"):
        values = json.loads(path.read_bytes())
        for mode in ("MRT","ZF"):
            for i,passed in enumerate(values[mode]["passed"]):
                if not passed:
                    missing[(path.stem,mode,i)] = values
    require(len(rows)==len(missing), "second-order coverage")
    count = 0
    error = 0.
    objective = 0.
    for r in rows:
        mode = r["mode"]
        i = r["layout"]
        ref = missing.pop((r["key"],mode,i))
        setup = ref["setup"]
        n,m,k,p,a = (setup[q] for q in ("n","m","kappa","power","aperture"))
        u,b,z = population(bank,n,m,[i])
        if i in approved.get((r["key"],mode),{}):
            r = approved[(r["key"],mode)][i]
            geom = Geometry(n,region(n,a))
            t = np.array(r["variable"])
            fn = Criterion(mode,n,u[0],b[0],k,p)
            y,grad = fn(t.ravel())
            slack,eq,cs = geom.residuals(t.ravel(),grad)
            require(slack>=-PRIMAL and max(eq,cs)<=DUAL+1e-8 and not r.get("cap",False), "second order")
            value = scalar_rates(direct(t[None],u,b,z,k),p)[mode].mean()
            error = max(error,float(abs(value-r["rate"])))
            f = bm.stats_mrt if mode=="MRT" else bm.stats_zf
            objective = max(objective,float(abs(f(t[None],None,u,b*p,k)[0]-y)))
            require(y>=ref[mode]["objective"][i]-2e-9 and abs(y-r["objective"])<1e-8, "tightening")
            count += 1
    require(not missing and count==sum(len(v)for v in approved.values()) and
            max(error,objective)<1e-7, "second stage replay")
    return dict(selected=len(rows),passed=count,rate_error=error,objective_error=objective)


def audit(root, bank, keys):
    results = []
    for key in keys:
        original = read(root,"results",key)
        require(original["key"] == key, "historical file")
        report = validate_terminal(original, bank, original.get("qt"))
        report["fixed"] = check_beam(root, key, bank, original["setup"])
        if (root/"refined"/(key+".json")).is_file():
            point = read(root,"refined",key)
            require(point["key"] == key and point["setup"] == original["setup"], "refined file")
            report["refined"] = check_refined(point, original, bank)
        results.append(report)
    return results


if __name__ == "__main__":
    from plan import plan
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--keys",nargs="+",choices=sorted(plan()),default=["p-100-30","p-6-30"])
    parser.add_argument("--all",action="store_true")
    args = parser.parse_args()
    bank = load_bank()
    for item in audit(HERE,bank,sorted(plan()) if args.all else args.keys):
        print(item["key"],max(item["errors"].values()),item["min_spacing"])
    print("Second-order checks",check_second_order(HERE,bank))
    if args.all:
        print("Fresh draws",check_resampling(HERE,bank))
    for n in (4,6):
        print(n,grid_verify(read(HERE,"grid",f"n{n}"),bank))
        print(n,check_ordered(HERE,bank,n))
