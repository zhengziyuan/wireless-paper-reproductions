"""Pairwise comparisons of locked designs. No scoring or selection from plot data."""
import csv
import io
import json
import numpy as np
from restart_design import (HERE, FULL, LAYOUTS, SIZES, MODES, LATTICE, SCREEN, BLIND, COARSE,
                            METHODS, ENDPOINTS, RANKED, prefix, require, load, read_design, picks)
from restart_rates import ORDERS, TOL

GROUPS = dict(compact=LATTICE[:1],wide=LATTICE[1:],blind=BLIND,screen=SCREEN,
              coarse=COARSE,polish=("polish",))
EXTRA = (("screen4","blind"),("mixed","screen4"),("mixed","coarse4"),
         ("mixed","blind"),("polished","mixed"))


def csv_text(data):
    stream = io.StringIO(newline="")
    out = csv.DictWriter(stream,list(data[0]),lineterminator="\n")
    out.writeheader()
    for row in data:
        out.writerow({key:format(v,".11g") if isinstance(v,(float,np.floating))
                      else v for key,v in row.items()})
    return stream.getvalue()


def estimate(values):
    y = np.asarray(values)
    require(y.shape==(LAYOUTS,) and np.isfinite(y).all(),"layout means")
    return float(y.mean()),float(y.std(ddof=1)/np.sqrt(LAYOUTS))


def compare(out,metric,y):
    out[metric],out[metric+"_se"] = estimate(y)
    out[metric+"_positive"] = int(np.count_nonzero(y>TOL))
    out[metric+"_negative"] = int(np.count_nonzero(y<-TOL))
    out[metric+"_max_abs"] = float(abs(y).max())


def ratio(a,b):
    """Clustered delta-method standard error for a ratio of pair totals."""
    a,b = np.array(a),np.array(b)
    require((a<=b).all() and b.sum()>0,"rank denominators")
    p = float(a.sum()/b.sum())
    return p,estimate(a-p*b)[1]/float(b.mean())


def ranked(observations,side):
    data = [r[side]["rank"] for r in observations]
    def values(k):
        return np.array([v[k] for v in data])
    out = {k:int(values(k).sum()) for k in
           ("pairs","distinct","fresh_ties","clear","original_agree","fresh_agree","clear_agree")}
    for k,d in (("original","distinct"),("fresh","distinct"),("clear","clear")):
        out[k+"_fraction"],out[k+"_se"] = ratio(values(k+"_agree"),values(d))
    for k in ("fit_gain","test_gain","apparent_best_gain"):
        compare(out,k,values(k))
    return out


def budgets(n,method):
    full = load(FULL/f"sets-{n}-{18 if n==4 else 12}.json")
    coarse = load(FULL/f"sets-{n}-04.json")
    small = int(method in ("coarse1","coarse4","mixed"))*coarse["total"]
    continuous = int(method in ("screen1","screen4","mixed"))*256
    high = int(method in ("dense","polished"))
    return dict(starts=0 if method=="dense" else len(METHODS[method]),
                screened_continuous=continuous,enumerated_coarse=small,
                dense_sets=high*full["total"],dense_shapes=high*full["shapes"])


def solver_summary(items):
    # All attempts in the named group are counted as if it were run by itself.
    counts = dict(attempts=len(items))
    for key in ("kept","passed","limit"):
        counts[key] = sum(int(t[key]) for t in items)
    counts["nonzero_status"] = sum(int(t["status"]!=0) for t in items)
    counts["failed_multiplier_fit"] = sum(int(not t["audit"]["nnls"]) for t in items)
    for key in ("steps","calls","jac_calls"):
        c = [t[key] for t in items]
        counts[key] = sum(c)
        counts["max_"+key] = max(c)
    for key in ("callbacks","decreases","infeasible","feasible_decreases"):
        c = [t["trials"][key] for t in items]
        counts[key] = sum(c)
        counts[key+"_runs"] = sum(x>0 for x in c)
    counts["largest_drop"] = max(t["trials"]["largest_drop"] for t in items)
    counts["minimum_trial_slack"] = min(t["trials"]["worst_slack"] for t in items)
    counts["minimum_return_slack"] = min(t["return_slack"] for t in items)
    counts["minimum_used_slack"] = min(t["audit"]["slack"] for t in items)
    counts["max_station"] = max(t["audit"]["station"] for t in items)
    counts["max_complement"] = max(t["audit"]["complement"] for t in items)
    return counts


def analyze(n,mode,tables):
    info = dict(n=n,mode=mode)
    designs = read_design(n,mode)
    scores = load(HERE/f"scores-{prefix(n,mode)}.json")
    observations = scores["rows"]
    require(scores["endpoints"]==list(ENDPOINTS) and scores["ranking"]==list(RANKED),
            "matching endpoint order")
    require(len(designs)==len(observations)==LAYOUTS,"paired sample count")
    for g,(layout,obs) in enumerate(zip(designs,observations,strict=True)):
        require(layout["layout"]==obs["layout"]==g,"layout identity")
        require(layout["selection"]==picks(layout["items"]),"frozen selection")
    for group,names in GROUPS.items():
        cells = [r["items"][k] for r in designs for k in names]
        tables["solvers"].append(dict(**info,group=group,**solver_summary(cells)))
    actual = [r["items"][k] for r in designs for k in ENDPOINTS
              if k!="grid" and k not in r["reused"]]
    totals = solver_summary(actual)
    totals["saved_duplicates"] = sum(len(r["reused"]) for r in designs)
    require(totals["attempts"]+totals["saved_duplicates"]==15*LAYOUTS,"restart counts")
    data = {}
    for method,keys in METHODS.items():
        chosen = [r["selection"][method] for r in designs]
        points = [r["items"][k] for r,k in zip(designs,chosen,strict=True)]
        idx = np.array([ENDPOINTS.index(k) for k in chosen])
        budget = budgets(n,method)
        usage = np.array([sum(r["items"][k]["calls"] for k in keys) for r in designs])
        out = dict(**info,method=method,**budget,
                   mean_calls=float(usage.mean()),max_calls=int(usage.max()),
                   passed=sum(int(p["passed"]) for p in points),
                   from_lattice=sum(k in LATTICE for k in chosen),
                   from_blind=sum(k in BLIND for k in chosen),
                   from_screen=sum(k in SCREEN for k in chosen),
                   from_coarse=sum(k in COARSE for k in chosen),
                   from_dense=sum(k in ("grid","polish") for k in chosen))
        row = dict(stat=np.array([p["stat"] for p in points]))
        for metric in ("original","fresh"):
            for side in ORDERS:
                row[side+"_"+metric] = np.array([r[side][metric][j]
                    for r,j in zip(observations,idx,strict=True)])
        for metric,array in row.items():
            out[metric],out[metric+"_se"] = estimate(array)
        tables["methods"].append(out)
        label = dict(**info,method=method,
                     changed=sum(p["order"]!=list(range(n)) for p in points))
        for metric in ("original","fresh"):
            compare(label,metric,row["sorted_"+metric]-row["raw_"+metric])
        e = np.array([r["paired_label_se"][j] for r,j in zip(observations,idx,strict=True)])
        label["fresh_conditional_se"] = float(np.linalg.norm(e)/LAYOUTS)
        tables["labels"].append(label)
        data[method] = row
    pairs = [(m,k) for m in METHODS for k in ("base","dense") if m!=k]+list(EXTRA)
    for m,k in pairs:
        delta = data[m]["stat"]-data[k]["stat"]
        if (k=="base" and m not in ("dense","polished")) or (m,k)==("polished","dense"):
            require(min(delta)>-TOL,"preserve incumbent")
        for side in ORDERS:
            out = dict(**info,method=m,against=k,order=side)
            compare(out,"stat",delta)
            for metric in ("original","fresh"):
                field = side+"_"+metric
                y = data[m][field]-data[k][field]
                compare(out,metric,y)
                out[metric+"_reversals"] = int(np.count_nonzero((y < -TOL)&(delta>TOL)))
            tables["gains"].append(out)
    for side in ORDERS:
        tables["ranking"].append(dict(**info,order=side,**ranked(observations,side)))
    for g,design in enumerate(designs):
        out = dict(**info,layout=g)
        for k in ("base","mixed","dense","polished"):
            out[k+"_selected"] = design["selection"][k]
            out.update({k+"_"+metric:float(z[g]) for metric,z in data[k].items()})
        tables["layouts"].append(out)
    return totals


def report():
    native = load(HERE/"native.json")
    tables = {k:[] for k in ("methods","gains","solvers","labels","ranking","layouts")}
    panels = {}
    for n in SIZES:
        for mode in MODES:
            panels[prefix(n,mode)] = analyze(n,mode,tables)
    for n in SIZES:
        for key in ("MRT","ZF"):
            o = next(r[key] for r in native["panels"] if r["n"]==n)
            p = panels[prefix(n,key)]
            rows = read_design(n,key)
            also = sum(int(r["items"][t]["passed"]) for r in rows for t in r["reused"])
            require(o["checked"]==16*LAYOUTS and o["certified"]==p["passed"]+also,
                    "terminal verification")
    items = list(panels.values())
    keys = ("attempts","saved_duplicates","passed","kept","limit","nonzero_status",
            "failed_multiplier_fit","steps","calls","jac_calls","callbacks","infeasible",
            "decreases","decreases_runs","feasible_decreases","feasible_decreases_runs")
    totals = {k:sum(p[k] for p in items) for k in keys}
    require(totals["attempts"]+totals["saved_duplicates"]==3000,"total runs")
    summary = dict(totals=totals,panels=panels)
    return {k:csv_text(rows) for k,rows in tables.items()},summary


if __name__=="__main__":
    files,summary = report()
    for name,text in files.items():
        require(text.encode()==(HERE/(name+".csv")).read_bytes(),"CSV replay")
    require(summary==load(HERE/"summary.json"),"summary replay")
    print(json.dumps(summary["totals"],indent=2))
