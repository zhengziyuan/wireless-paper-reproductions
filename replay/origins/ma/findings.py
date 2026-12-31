"""Derive numeric claims and disclosure counts from the released evidence."""
from __future__ import annotations
import csv
import json
from collections import Counter

import numpy as np

from channels import HERE, require
from plan import plan
from metrics import interval
from references import STRICT
from tables import read_file
from measurement import read_rows
from contacts import final_selection


def rows(root, f):
    with (root/"tables"/f"fig{f:02d}.csv").open(encoding="utf8", newline="") as fp:
        return list(csv.DictReader(fp))


def contrast(a):
    x = np.asarray(a)
    return dict(n=len(a), mean=float(x.mean()), maximum=float(x.max()), minimum=float(x.min()),
                positive=int(np.sum(x>1e-8)), negative=int(np.sum(x < -1e-8)),
                average_absolute=float(np.mean(abs(x))), worst_absolute=float(abs(x).max()))


def agreement(root):
    all_mobile = []
    summary = {}
    for f in range(5,13):
        group = [q for q in rows(root,f) if q["curve"].startswith("MA-")]
        d = np.asarray([float(q["difference"]) for q in group])
        all_mobile.extend(d.tolist())
        summary[str(f)] = contrast(d)
        if f in (9,10):
            z = [float(r["alternative"])-float(r["reference"]) for r in group]
            summary[f"{f}_pitch_only"] = contrast(z)
            summary[f"{f}_driver_conventions"] = contrast([
                z[i] if r["curve"]=="MA-ZF" else d[i] for i,r in enumerate(group)])
            summary[f"{f}_separate"] = {
                mode:dict(coupled=contrast([d[i] for i,r in enumerate(group) if r["curve"]==mode]),
                          pitch=contrast([z[i] for i,r in enumerate(group) if r["curve"]==mode]))
                for mode in ("MA-MRT","MA-ZF")}
    zf = read_file(root,"results/pitch-4-100-10")["ZF"]["mean"]
    summary["zf_region_driver_slice"] = interval(zf[25:30])
    x = np.asarray(all_mobile)
    require(len(x) == 200, "mobile abscissas")
    summary["all"] = contrast(x)
    summary["thresholds"] = {str(d):int(np.sum(abs(x)<=d)) for d in [.001,.01,.05,.1,.2,.5,1.]}
    return summary


def raster_three(root):
    # Compare the piecewise linear simulated trajectory with every visible
    # column of the separate calibrated raster. Never fill an obscured column.
    archive = read_file(STRICT,"fig03/readings")["strokes"]
    report = {}
    for key, points in archive.items():
        k = int(key.rsplit("kappa",1)[1])
        t = read_file(root,f"results/p-{k}-30")["MRT"]["trace"]["curves"]
        path = t["iid"]["mean"] if key.startswith("actual") else t["lower"]
        x, top, bottom = np.array(points).T
        abscissa = 1+(x-60.5)*599/597
        rate = 8+(473-(top+bottom)/2)*12/462
        delta = np.interp(abscissa,np.arange(601),path)-rate
        report[key] = contrast(delta)
    require(sum(x["n"] for x in report.values())==1877, "visible columns")
    return report


def samples(root):
    points = 0
    neg, fixed, cap = 0, 0, 0
    joint_cap = 0
    moves = 0
    maximum_support = 0.
    maximum_primal = 0.
    minimum_slack = 0.
    trace_rates = 0
    histories = 0
    users = 0
    single_user = 0
    allocated, shift, total_beams = [], [], 0
    worst_negative = 0.
    trajectory = []
    for key,cfg in plan().items():
        record = read_file(root,"results/"+key)
        points += 1
        for mode in ("MRT","ZF"):
            r = record[mode]
            users += len(r["mean"])
            single_user += int(cfg["m"]==1)*len(r["mean"])
            moves += r["diagnostics"]["moves"]
            maximum_support = max(maximum_support, r["diagnostics"]["support_ratio"])
            maximum_primal = max(maximum_primal, r["diagnostics"]["primal_ratio"])
            minimum_slack = min(minimum_slack,r["diagnostics"]["lower_slack"])
            if cfg["trace"]:
                trace_rates += r["trace"]["samples"]
                histories += 1
            trajectory.extend(r["first"])
        if cfg["fixed"]:
            fixed += 1
            x = record["fixed"]
            neg += x["negative"]
            worst_negative = min(worst_negative,x["min_power"])
            score = float(np.mean(x["mean"]["ZF"]))
            delta = float(np.mean(x["mean"]["relaxed_ZF"]))-score
            shift.append(dict(key=key,negative=x["negative"],physical=score,difference=delta))
            cap += record["qt"]["log"]["cap"]
            allocated.append(record["qt"]["log"]["max_gap"])
        if (root/"beam-qt"/(key+".json")).is_file():
            full = read_file(root,"beam-qt/"+key)
            joint_cap += full["log"]["limit"]
            total_beams += 500
    return dict(points=points, designs=users, single=single_user, first_stop_max=max(trajectory),
                moves=moves, support_fraction=maximum_support, primal_fraction=maximum_primal,
                lower_slack=minimum_slack, traces=histories, trace_scores=trace_rates,
                fixed_points=fixed, fixed_draws=500*fixed, negative=neg, minimum_power=worst_negative,
                corrections=shift, amplitude_caps=cap, amplitude_support=max(allocated),
                full_draws=total_beams, full_caps=joint_cap)


def refinements(root):
    counters = {}
    accepted = final_selection(root)
    for mode in ("MRT","ZF"):
        changes, obj, over, residual, failed, final_rates = [],[],[],[],[],[]
        fixed_count = 0
        old_steps = []
        callers = Counter()
        sweeps = 0
        chosen = Counter()
        slots = 0
        for p in sorted((root/"refined").glob("*.json")):
            new = json.loads(p.read_bytes())[mode]
            old = read_file(root,"results/"+p.stem)[mode]
            changes.extend((np.array(new["mean"])-old["mean"]).tolist())
            obj.extend((np.array(new["objective"])-old["objective"]).tolist())
            x = np.array(new["mean"])
            for i,r in accepted.get((p.stem,mode),{}).items():
                x[i] = r["rate"]
                fixed_count += 1
            final_rates.extend((x-old["mean"]).tolist())
            over.extend((np.array(new["mean"])-new["fixed"]).tolist())
            residual.extend(new["residual"])
            chosen.update(new["selected"])
            failed.extend([dict(key=p.stem,layout=g,residual=new["residual"][g])
                           for g,ok in enumerate(new["passed"]) if not ok])
            n = len(old["positions"][0])
            sweeps += sum(old["first"])*n
            old_steps.extend(old["first"])
            slots += 1
            for z in new["starts"]:
                callers.update(steps=z["steps"], objective_calls=z["calls"], caps=z["caps"],
                               rejected=z["rejects"], missed=sum(not y for y in z["stationarity"]))
        counters[mode] = dict(settings=slots, selected=dict(chosen), failed=failed,
                               max_residual=max(residual), rate=contrast(changes),
                               objective=contrast(obj), matched=contrast(over), solver=dict(callers),
                               polished=contrast(final_rates), corrections=fixed_count,
                               published_moves_to_stop=sweeps, median_sweeps=float(np.median(old_steps)))
    return counters


def physical_extensions(root):
    law = dict(errors=[], witnesses=0, averages={})
    for path in sorted((root/"conditional").glob("*.json")):
        record = json.loads(path.read_bytes())
        law["averages"][path.stem] = {}
        for name,value in record["ZF"].items():
            law["errors"].append(value["quadrature"])
            law["witnesses"] += value["abscissas"]
            law["averages"][path.stem][name] = np.mean(value["means"],axis=0).tolist()
    law["max_error"] = max(law.pop("errors"))
    grid, counts = {}, {}
    for n in (4,6):
        shifts = read_file(root,f"grid/finite-{n}")
        design = read_file(root,f"grid/n{n}")
        check = {}
        for mode in ("MRT","ZF"):
            train, new = [np.array([x[mode][name] for x in shifts["layouts"]])
                          for name in ("train","validation")]
            require(train.shape==new.shape==(50,3), "complete ordered experiment")
            check[mode] = dict(training=train.mean(axis=0).tolist(), held_out=new.mean(axis=0).tolist(),
                               train_gain=interval(train[:,2]-train[:,0]),
                               test_gain=interval(new[:,2]-new[:,0]),
                               order_train=interval(train[:,1]-train[:,0]),
                               order_test=interval(new[:,1]-new[:,0]),
                               local_caps=sum(r["checks"].get("cap",0) for r in design[mode]["rows"]))
        grid[str(n)] = check
    for record in read_file(root,"drift")["rows"]:
        by_method = {}
        for mode in ("MRT","ZF"):
            v = record[mode]["rows"]
            by_method[mode] = {}
            for protocol in ("nominal","guarded"):
                by_method[mode][protocol] = dict(
                    infeasible=sum(row[protocol]["violation"][0] for row in v),
                    at_max=v[-1][protocol]["violation"][0],
                    min_distance=min(row[protocol]["violation"][1]for row in v),
                    rates=[v[0][protocol]["antenna"]["mean"], v[-1][protocol]["user"]["mean"],
                           v[-1][protocol]["antenna"]["mean"]])
        counts[record["key"]] = by_method
    return dict(conditional=law, ordered=grid, drift=counts)


def estimates(root):
    report = {}
    for n in (4,6):
        source = read_rows(root,n)
        result = {}
        for mode in ("MRT","ZF"):
            data = [r[mode] for r in source]
            result[mode] = dict(
                baseline=data[0]["user"]["mean"],
                final_user=data[-1]["user"], final_antenna=data[-1]["antenna"],
                delta_user=data[-1]["user_gain"], delta_antenna=data[-1]["antenna_gain"],
                violations=sum(r["violation"][0] for r in data),
                at_max=data[-1]["violation"][0],
                min_distance=min(r["violation"][1] for r in data),
                motions=sum(r["moves"] for r in data[1:]),
                max_stop=max(max(r["first"]) for r in data[1:]))
        report[str(n)] = result
    return report


def stronger(root):
    summary = {}
    for mode in ("MRT","OPT"):
        by_setting = {}
        totals = Counter()
        extras = []
        for path in sorted((root/"beams").glob("*.json")):
            key = path.stem
            x = json.loads(path.read_bytes())[mode]
            old = read_file(root,"results/"+key)
            flex = read_file(root,"refined/"+key)
            if mode=="MRT":
                historical = old["qt"]["mean"]
                power = x["checks"]["power"]
                totals.update(changed=power["improved"], polish=power["polished"],
                              polished_caps=power["caps"], power_failed=power["failed"])
                extras.append(power["gap"])
            else:
                historical = read_file(root,"beam-qt/"+key)["mean"]
            diff = np.array(x["mean"])-historical
            record = x["checks"]
            totals.update(draws=500, selected_caps=record["selected_cap"])
            for start in record["starts"]:
                totals.update(caps=start["cap"],steps=start["steps"],starts=500,
                              original_steps=start["first_budget"],missed=start["first_missed"])
            controls = {}
            for method in ("MRT","ZF"):
                controls[method] = interval(np.array(flex[method]["mean"])-x["mean"])
            by_setting[key] = dict(mean=float(np.mean(x["mean"])), change=interval(diff),
                                   mobile_minus_fixed=controls)
        require(len(by_setting)==39, "complete power and factor baselines")
        summary[mode] = dict(counts=dict(totals), points=by_setting,
                             maximum_power_gap=max(extras) if extras else None)
    return summary


def resampling(root):
    rates = {}
    for mode in ("MRT","ZF"):
        values = {}
        for path in sorted((root/"fresh").glob("*.json")):
            item = json.loads(path.read_bytes())[mode]
            mu = {k:float(np.mean(v)) for k,v in item["means"].items()}
            values[path.stem] = dict(means=mu, gain=item["gain"],
                                     matched=item["over_fixed"],
                                     difference=item["original_sampling_delta"])
        require(len(values)==39, "same-layout validation")
        rates[mode] = values
    held = {}
    for path in sorted((root/"heldout").glob("*.json")):
        item = json.loads(path.read_bytes())
        out = {}
        for family in ("folded","xy"):
            out[family] = {}
            for mode in ("MRT","ZF"):
                test = item[family][mode]
                out[family][mode] = dict(rate=interval(test["mean"]),
                                         matched=test["over_fixed"], wide=test["over_initial"],
                                         passes=sum(test["passed"]),
                                         caps=sum(u["caps"] for u in test["starts"]))
        held[path.stem] = out
    require(len(held)==6, "held-out validation")
    return dict(fresh=rates, heldout=held)


def build(root=HERE):
    return dict(agreement=agreement(root), raster=raster_three(root), samples=samples(root),
                refinements=refinements(root), observation=estimates(root),
                enhanced_fixed=stronger(root), **resampling(root), **physical_extensions(root))


if __name__ == "__main__":
    result = build()
    require(result == read_file(HERE,"findings"), "derived summary mismatch")
    print(result["agreement"]["all"])
    print("Distinct fixed settings",result["samples"]["fixed_points"])
