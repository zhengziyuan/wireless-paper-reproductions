"""Assemble the full-grid comparisons from certified placement and rate files."""
import csv
import io
import json
import math
import numpy as np
from fullgrid_search import (HERE, SOURCE, MODES, case_file, divisions, LAYOUTS,
                             relation, require)
from fullgrid_rates import read, CONTROL
from metrics import interval


def csv_text(data):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream,list(data[0]),lineterminator="\n")
    writer.writeheader()
    for row in data:
        writer.writerow({k:format(v,".11g") if isinstance(v,(float,np.floating)) else v
                         for k,v in row.items()})
    return stream.getvalue()


def delta(a):
    return dict(**interval(a),negative=int(np.count_nonzero(a < -1.e-8)),
                positive=int(np.count_nonzero(a > 1.e-8)),
                minimum=float(np.min(a)),maximum=float(np.max(a)))


def rate_record(n,d):
    return read(HERE/f"rates-{n}-{d:02d}.json")


def values(page,mode,name):
    q = page[mode]["methods"][name]
    x = np.array([q[k] for k in ("stat","original","fresh")])
    require(x.shape==(3,LAYOUTS) and np.isfinite(x).all(),"geometry means")
    return x


def sensitivity(header,compared,base):
    summary = dict(**header)
    for k,vec in zip(("stat","original","fresh"),compared-base,strict=True):
        for name,val in delta(vec).items():
            summary[k+"_"+name] = val
    return summary


def group(n):
    figure = 17+n//2
    controls = rate_record(n,0)
    inputs = {d:read(case_file(n,d)) for d in divisions(n)}
    actual = {d:rate_record(n,d) for d in divisions(n)}
    table = []
    method_rows = []
    matched = []
    ordered = []
    nested = []
    controls_order = list(CONTROL)
    summary = dict(figure=figure,n=n,layouts=LAYOUTS,
            feasible_per_model=LAYOUTS*sum(r["total"] for r in inputs.values()),
            shapes_per_model=LAYOUTS*sum(r["shapes"] for r in inputs.values()))
    trace = read(SOURCE/"grid"/f"finite-{n}.json")
    require(trace["count"]==math.factorial(9)//math.factorial(9-n) and
            len(trace["layouts"])==LAYOUTS,"ordered population")
    for mode in MODES:
        ref = {k:values(controls,mode,k) for k in controls_order}
        aggregates = {}
        for d in divisions(n):
            row = actual[d][mode]
            packet = inputs[d]
            designs = {k:values(actual[d],mode,k) for k in row["methods"]}
            x = designs["grid"]
            aggregates[d] = x
            require(np.min(x[0]-designs["prior"][0])>=-1.e-8,"local comparison")
            cross = np.max(abs(x[0]-designs["native"][0]))
            require(cross<1.e-8,"cross-language criterion")
            info = dict(figure=figure,n=n,mode=mode,D=d)
            header = dict(info,sets=packet["total"],shapes=packet["shapes"])
            for key,value in zip(("stat","original","fresh"),x,strict=True):
                v = interval(value)
                header[key] = v["mean"]
                header[key+"_se"] = v["se"]
            header["conditional_se"] = row["methods"]["grid"]["conditional_se"]
            for k,y in {**ref,**designs}.items():
                if k!="grid":
                    matched.append(sensitivity(dict(**info,against=k),x,y))
                if k in ("prior","sorted_prior","source","refined","fixed","wide"):
                    for j,code in enumerate(("stat","original","fresh")):
                        header[k+"_"+code] = float(y[j].mean())
                if d==3 or k not in ref:
                    # D=0 for each control ensures it is counted only once.
                    axis = 0 if k in ref else d
                    v = dict(figure=figure,n=n,mode=mode,D=axis,method=k)
                    for j,metric in enumerate(("stat","original","fresh")):
                        q = interval(y[j])
                        v[metric] = q["mean"]
                        v[metric+"_se"] = q["se"]
                    method_rows.append(v)
            header["same_strict"] = row["relations"].count("same")
            header["translated"] = row["relations"].count("translated")
            header["inverted"] = row["relations"].count("inverted")
            header["other"] = row["relations"].count("other")
            header["deployment_changes"] = row["tie_changes"]
            header["coarse_changes"] = row["coarse_changes"]
            header["strict_fresh_change"] = float(np.max(abs(designs["frozen"][2]-designs["frozen_native"][2])))
            header["max_cross_score"] = float(cross)
            table.append(header)
            if d==3:
                for label in ("prior","permuted","oracle"):
                    y = designs[label]
                    p = dict(**info,method=label,ordered_arrays=trace["count"])
                    for j,metric in enumerate(("stat","original","fresh")):
                        p[metric] = float(y[j].mean())
                        a = interval(y[j]-designs["prior"][j])
                        p[metric+"_effect"] = a["mean"]
                        p[metric+"_paired_se"] = a["se"]
                    ordered.append(p)
        for d,x in aggregates.items():
            for e,y in aggregates.items():
                if d<e and (e-1)%(d-1)==0:
                    require(np.min(y[0]-x[0])>=-1.e-8,"nested statistical optimum")
                    nested.append(sensitivity(dict(figure=figure,n=n,mode=mode,coarse=d,fine=e),y,x))
        lines = [r for r in table if r["mode"]==mode]
        pairs = [r for r in nested if r["mode"]==mode]
        checks = [r[mode]["check"] for r in (controls,*actual.values())]
        summary[mode] = dict(placements=len(lines)*LAYOUTS,
            same=sum(r["same_strict"] for r in lines),
            translated=sum(r["translated"] for r in lines),
            inverted=sum(r["inverted"] for r in lines),
            other=sum(r["other"] for r in lines),
            changed=sum(r["deployment_changes"] for r in lines),
            coarse_changes=sum(r["coarse_changes"] for r in lines if r["D"]<=4),
            min_gain=min(r["stat"]-r["prior_stat"] for r in lines if r["D"]>4),
            max_gain=max(r["stat"]-r["prior_stat"] for r in lines if r["D"]>4),
            max_score_change=max(r["max_cross_score"] for r in lines),
            max_strict_rate_difference=max(r["strict_fresh_change"] for r in lines),
            nested_pairs=LAYOUTS*len(pairs),
            original_decreases=sum(r["original_negative"] for r in pairs),
            fresh_decreases=sum(r["fresh_negative"] for r in pairs),
            first=lines[0]["fresh"],last=lines[-1]["fresh"],
            max_power_error=max(r["power_error"] for r in checks),
            max_leakage=max(r["leakage_amplitude"] for r in checks))
    return table,method_rows,matched,ordered,nested,summary


def report():
    tables = {}
    methods = []
    changes = []
    order = []
    pairs = []
    summary = {}
    for n in (4,6):
        table,m,c,q,p,info = group(n)
        key = "fig"+str(info["figure"])
        tables[key] = csv_text(table)
        summary[key] = info
        methods.extend(m)
        changes.extend(c)
        order.extend(q)
        pairs.extend(p)
    tables.update(methods=csv_text(methods),paired=csv_text(changes),
                  ordering=csv_text(order),nested=csv_text(pairs))
    return tables,summary


if __name__=="__main__":
    tables,info = report()
    for name,text in tables.items():
        require((HERE/(name+".csv")).read_bytes()==text.encode(),"regenerate "+name)
    print(json.dumps(info,indent=2))
