"""Verify the saved draw tables and construct descriptive summaries."""
import argparse
import csv
import io
import json
import math
import numpy as np
from rebuild_ceilings import (source, compare, class_of, read_table, instance, HERE,
                              COUNT, METHODS, KINDS, ROOT, need)


def frame(rows):
    f = io.StringIO(newline="")
    w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    for row in rows:
        w.writerow({k:format(v,".11g") if isinstance(v,(float,np.floating)) else v for k,v in row.items()})
    return f.getvalue()


def detail(x):
    return dict(minimum=float(x.min()), median=float(np.median(x)),
                q95=float(np.quantile(x,.95)), maximum=float(x.max()))


def metadata(i,q):
    d = q["description"]
    panel = q["panel"]
    x = q["index"]
    return dict(case=i, panel=panel, point=x, U=d["users"],
                factor_dB=round(10.*math.log10(d["ratio"])),
                elements=round(d["amplitude"]*100000.), n=COUNT)


def one(i):
    q = source(i)
    info = metadata(i,q)
    data = read_table(HERE/f"draws-{i:02d}.csv")
    need(np.array_equal(data["draw"],np.arange(COUNT)), "zero-based sample order")
    columns = {k:v for k,v in data.items() if k!="draw" and not k.endswith("_gap")}
    rebuilt,check = compare(i,columns)
    need(list(rebuilt)==list(data),"draw columns")
    need(max(max(abs(data[k]-y)) for k,y in rebuilt.items())<1.e-9, "all differences")
    means = dict(info)
    methods = []
    brackets = []
    for cls in KINDS:
        upper = data[cls+"_upper"]
        means[cls+"_upper"] = upper.mean()
        if info["U"]==1:
            lower = data[cls+"_lower"]
            delta = upper-lower
            need(delta.min()>0., "valid single-user bracket")
            brackets.append(dict(**info,kind=cls,lower=lower.mean(),
                          upper=upper.mean(),width=delta.mean(),**detail(delta)))
    for tag in METHODS:
        instrument = class_of(tag)
        raw = np.asarray(q["raw"][tag])
        gap = data[tag+"_gap"]
        baseline = means[instrument+"_upper"]
        need(gap.min()>0. and abs(gap.mean()+raw.mean()-baseline)<1.e-9,"mean slack")
        saved = q["methods"].get(tag)
        blocked = limited = minimum_mean = maximum_mean = max_gain = None
        if saved:
            bad = saved["blocked"]+saved["limited"]
            blocked,limited = len(saved["blocked"]),len(saved["limited"])
            need(len(bad)+saved["stops"]==COUNT and len(set(bad))==len(bad)
                 and all(0<=d<COUNT for d in bad),"stop partition")
            missing = np.array(bad,dtype=int)
            minimum_mean = raw.mean()-raw[missing].sum()/COUNT
            max_gain = gap[missing].sum()/COUNT
            maximum_mean = raw.mean()+max_gain
        means[tag] = raw.mean()
        methods.append(dict(**info,method=tag,cap=instrument,rate=raw.mean(),
                 upper=baseline,gap=gap.mean(),paired_se=gap.std(ddof=1)/np.sqrt(COUNT),
                 fraction=raw.mean()/baseline,**detail(gap),
                 stopped=saved["stops"] if saved else None,
                 blocked=blocked,limited=limited,min_replaced=minimum_mean,
                 max_replaced=maximum_mean,max_flagged_gain=max_gain,
                 worst_power_error_W=saved["max_error"] if saved else None,
                 min_protection_margin=saved["min_margin"] if saved else None))
    means["best_per_draw"] = means["any_upper"]-data["best_gap"].mean()
    means["best_gap"] = data["best_gap"].mean()
    means["min_cone"] = data["cone_slack"].min()
    means["remaining_W"] = data["remaining_W"].mean()
    means["identity_upper"] = data["identity_upper"].mean() if not brackets else None
    means["direct_tangent"] = data["direct_tangent"].mean() if not brackets else None
    means["random_tangent"] = data["random_tangent"].mean() if not brackets else None
    means["tangent_upper"] = data["tangent_upper"].mean() if brackets else None
    means["coupled_upper"] = data["coupled_upper"].mean() if brackets else None
    means["coupled_tighter"] = None
    if brackets:
        left = data["tangent_upper"]
        right = data["coupled_upper"]
        need(max(abs(np.minimum(left,right)-data["any_upper"]))<1.e-9,"single minimum")
        means["coupled_tighter"] = int(np.count_nonzero(right<left))
    if not brackets:
        need(np.max(data["any_upper"]-data["identity_upper"])<1.e-8,"best verified shape")
        need(np.min(data["direct_tangent"])>=-1.e-9 and np.min(data["random_tangent"])>=-1.e-9,
             "tangent tolerance")
    check["shared_slack"] = float(min(data["any_upper"]-q["raw"]["Random"]))
    need(check["shared_slack"]>0., "random also satisfies the common-phase bound")
    return means,methods,brackets,check


def replace_tests(methods):
    """Sensitivity to arbitrary feasible changes of the non-stopped rows."""
    by_case = {(r["case"],r["method"]):r for r in methods}
    pairs = [("Joint","Trust"),("Joint","Alternating"),("Trust","Random"),("Random","Direct")]
    result = []
    for a,b in pairs:
        left = []
        right = []
        overlap = []
        for i in range(35):
            x,y = by_case[i,a],by_case[i,b]
            if x["min_replaced"]>y["max_replaced"]+2.e-7:
                left.append(i)
            elif y["min_replaced"]>x["max_replaced"]+2.e-7:
                right.append(i)
            else:
                overlap.append(i)
        result.append(dict(first=a,second=b,first_above=left,second_above=right,unresolved=overlap))
    return result


def build():
    means,methods,brackets,checks = [],[],[],[]
    for i in range(35):
        x,y,z,q = one(i)
        means.append(x)
        methods.extend(y)
        brackets.extend(z)
        checks.append(q)
    need((len(means),len(methods),len(brackets))==(35,245,30),"coverage")
    files = dict(means=frame(means),methods=frame(methods),single=frame(brackets))
    counts = dict(cases=len(means),draws=COUNT*len(means),tests=COUNT*len(methods),
             fixed_witnesses=COUNT*len(brackets),beams=sum(r["beams"] for r in checks),
             observed_deficit=max(r["deficit"] for r in checks),
             power_error=max(r["power_max_W"] for r in checks),
             rate_error=max(r["sample_error"] for r in checks),
             minimum_slack=min(x["minimum"] for x in methods),
             random_shared_slack=min(x["shared_slack"] for x in checks),
             margin_by_method={tag:min(x["minimum"] for x in methods if x["method"]==tag) for tag in METHODS})
    multi = [r for r in means if r["U"]>1]
    counts["shape_reduction"] = detail(np.array([x["identity_upper"]-x["any_upper"] for x in multi]))
    counts["joint_gap"] = detail(np.array([x["any_upper"]-x["Joint"] for x in multi]))
    single = [r for r in means if r["U"]==1]
    counts["single_draws"] = COUNT*len(single)
    counts["coupled_tighter"] = sum(r["coupled_tighter"] for r in single)
    counts["coupled_improvement"] = max(r["tangent_upper"]-r["any_upper"] for r in single)
    counts["single_joint_gap"] = detail(np.array([x["any_upper"]-x["Joint"] for x in single]))
    counts["brackets"] = {
        cls:dict(mean=float(np.mean([x["width"] for x in brackets if x["kind"]==cls])),
                 largest=max(r["maximum"] for r in brackets if r["kind"]==cls))
        for cls in KINDS}
    counts["stop_sensitivity"] = replace_tests(methods)
    counts["unsettled"] = {tag:sum(COUNT-r["stopped"] for r in methods if r["method"]==tag)
                           for tag in METHODS if tag!="AO20"}
    need(counts["minimum_slack"]>0.,"strict check on every rate")
    return files,counts


def native_rates(selected=None):
    """Check every realization from the separate MATLAB optimizations."""
    rows = []
    for i in (range(35) if selected is None else selected):
        file = ROOT/"physical-native"/f"mt-{i:02d}.json"
        need(file.is_file(), "missing native control " + file.name)
        q = json.loads(file.read_bytes())
        cfg = instance(i)
        need((q["panel"],q["index"])==("physical-"+cfg["panel"],cfg["index"]),
             "native geometry")
        need(q["admitted"]==list(range(COUNT)) and not q["excluded"], "native sample order")
        tab = read_table(HERE/f"draws-{i:02d}.csv")
        for method in METHODS:
            if method=="AO20":
                x = q["Alternating"]["AO20"]
            else:
                s = q[method]
                need(s["max_power"]<1.e-7 and s["min_margin"]>=-1.e-8,"native feasibility")
                x = s["rates"]
            need(len(x)==COUNT,"native draws")
            cap = tab[class_of(method)+"_upper"]
            diff = cap-np.asarray(x).reshape(-1)
            need(min(diff)>0., "native margin")
            rows.append(dict(case=i,method=method,rate=np.mean(x),upper=cap.mean(),
                              mean_gap=diff.mean(),minimum=diff.min()))
    return rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native",action="store_true")
    args = parser.parse_args()
    files,summary = build()
    for name,text in files.items():
        need((HERE/(name+".csv")).read_bytes()==text.encode(), "replay "+name)
    print(json.dumps(summary,indent=2))
    rows = native_rates()
    need(len(rows)==35*len(METHODS),"complete native rate bank")
    print("MATLAB rate checks",COUNT*len(rows),"minimum slack",min(r["minimum"]for r in rows))
    if args.native:print(frame(rows))

