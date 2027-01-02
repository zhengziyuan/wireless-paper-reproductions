"""Primary figure data, generated entirely from simulated numerical runs.

This module never opens comparison tables, EPS, raster or preprint data.
All reported receiver rates are simulated sums in bit/s/Hz.
"""
from __future__ import annotations

import csv
import io
import json

import numpy as np

from channels import HERE, require
from contacts import final_selection
from measurement import read_rows
from metrics import interval
from plan import axes

COLUMNS = ("figure","panel","curve","x","x_unit","value","se","calculation")


def get(root,name):
    return json.loads((root/(name+".json")).read_bytes())


def csv_rows(text):
    return list(csv.DictReader(io.StringIO(text)))


def panel(root,f,substitutions):
    rows = []

    def put(group,label,x,unit,value,why,se=None):
        require(np.isfinite(value) and (se is None or np.isfinite(se)), "finite simulation")
        rows.append((f,group,label,x,unit,value,se,why))

    def means(group,label,x,unit,observations,why):
        require(len(observations)==50,"paired layout means")
        q = interval(observations)
        put(group,label,x,unit,q["mean"],why,q["se"])

    if f in (3,4):
        for k in (6,100):
            mode = "MRT" if f==3 else "ZF"
            result = get(root,f"results/p-{k}-30")[mode]["trace"]["curves"]
            for j in range(1,601):
                put(k,"MC",j,"sweep",result["iid"]["mean"][j],"iid_log_rate",result["iid"]["se"][j])
                put(k,"minorant",j,"sweep",result["lower"][j],"last_subproblem")
                put(k,"statistical",j,"sweep",result["actual"][j],"updated_design_objective")
    elif f<=12:
        unit = ("dBm" if f<=6 else "dB" if f<=8 else
                "wavelengths" if f<=10 else "users")
        for group,settings in axes(f).items():
            for x,key in settings:
                improved = get(root,"refined/"+key)
                source = get(root,"results/"+key)
                for mode in ("MRT","ZF"):
                    vals = improved[mode]["mean"].copy()
                    changed = substitutions.get((key,mode),{})
                    for layout,row in changed.items():
                        vals[layout] = row["rate"]
                    require(sum(improved[mode]["passed"])+len(changed)==50,
                            "every selected array must pass the first-order checks")
                    means(group,"MA-"+mode,x,unit,vals,"joint_and_checked_contacts")
                if f in (9,10):
                    continue
                if f in (11,12):
                    data = get(root,"loading/"+key)["fixed"]["mean"]
                    if key.startswith("p-"):
                        original = get(root,"retained/"+key)["MRT"]["mean"]
                        require(np.max(abs(np.subtract(data,original)))<1.e-7,"shared MRT policy")
                        data = original
                    means(group,"FPA-MRT",x,unit,data,"instantaneous_feasible_candidates")
                else:
                    strong = get(root,"retained/"+key)
                    for mode in ("MRT","OPT"):
                        means(group,"FPA-"+mode,x,unit,strong[mode]["mean"],
                              "instantaneous_feasible_candidates")
                means(group,"FPA-ZF",x,unit,source["fixed"]["mean"]["ZF"],"nonnegative_water_filling")
    elif f<=16:
        mode = "MRT" if f in (13,15) else "ZF"
        for db,settings in axes(f).items():
            trace = get(root,"results/"+settings[0][1])[mode]["trace"]["curves"]
            for name in ("iid","bessel","sinc"):
                item = trace[name]
                for j in range(1,601):
                    put(db,name,j,"sweep",item["mean"][j],"all_ten_logs",item["se"][j])
    elif f in (17,18):
        if f==18:
            designs = {r["key"]:r for r in get(root,"drift")["rows"]}
        for n,key in ((6,"p-100-30"),(4,"k-4-40")):
            if f==17:
                data = read_rows(root,n)
            for mode in ("MRT","ZF"):
                if f==17:
                    for v in data:
                        value = v[mode]["user"]
                        put(n,mode,v["user"],"metres",value["mean"],
                            "design_from_noisy_location",value["se"])
                else:
                    for row in designs[key][mode]["rows"]:
                        guarded = row["guarded"]
                        require(guarded["violation"][0]==0,"actuator feasibility")
                        value = guarded["antenna"]
                        put(n,mode,row["antenna_error"],"wavelengths",value["mean"],
                            "worst_case_actuator_reserve",value["se"])
    else:
        n = 4 if f==19 else 6
        design = get(root,f"grid/n{n}")
        coarse = get(root,"grid/continuous")[str(n)]
        for mode in ("MRT","ZF"):
            for v in design[mode]["rows"]:
                x = v["D"]
                means(n,mode+"_grid",x,"sites_per_axis",v["mean"],
                      "all_feasible_sets" if v["exact"] else "one_element_search")
                means(n,mode+"_coordinate",x,"sites_per_axis",coarse[mode]["mean"],
                      "continuous_sequential_constant")
                means(n,mode+"_joint",x,"sites_per_axis",design[mode]["mean"],
                      "continuous_joint_constant")
    require(len(set(row[:4] for row in rows))==len(rows),"distinct plotted points")
    stream = io.StringIO()
    writer = csv.writer(stream,lineterminator="\n")
    writer.writerow(COLUMNS)
    writer.writerows(rows)
    return stream.getvalue()


def make_curves(root=HERE):
    chosen = final_selection(root)
    return {f"fig{f:02d}":panel(root,f,chosen) for f in range(3,21)}


def verify(root=HERE):
    data = make_curves(root)
    for name,text in data.items():
        require((root/"curves"/(name+".csv")).read_bytes()==text.encode(),name)
    return sum(len(csv_rows(text)) for text in data.values())


if __name__=="__main__":
    print("Reproduced",verify(),"primary figure rows")
