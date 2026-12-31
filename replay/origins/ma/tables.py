"""Prepare per-figure CSV tables, preserving every measured difference.

No optimizer imports this module. Curves join by exact settings, legends
and abscissas, without shifts, gain fits or interpolation over missing points.
"""
from __future__ import annotations
import csv
import io
import json

import numpy as np

from channels import HERE, require
from metrics import interval
from measurement import read_rows
from contacts import final_selection
from plan import axes
from references import METHODS, all_refs, STRICT

COLUMNS = ["figure", "panel", "curve", "x", "reference", "source", "difference",
           "se", "physical", "optimized", "paired_se", "alternative", "polished"]


def as_csv(rows):
    s = io.StringIO()
    writer = csv.DictWriter(s, fieldnames=COLUMNS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return s.getvalue()


def read_file(root, name):
    return json.loads((root/(name+".json")).read_bytes())


def evaluate(f, what, source, alt, full, mobile, fixed):
    code = what.split("-")[1]
    measured = policy = second = None
    if what.startswith("MA-"):
        a = np.asarray(source[code]["mean"])
        measured = a
        if mobile is not None:
            policy = np.array(mobile[code]["mean"])
        if alt is not None:
            second = alt[code]["mean"]
    elif code == "ZF":
        a = np.asarray(source["fixed"]["mean"]["relaxed_ZF"])
        measured = source["fixed"]["mean"]["ZF"]
        policy = np.asarray(measured)
    elif code == "MRT":
        a = np.asarray(source["qt"]["lower"])
        measured = source["qt"]["mean"]
        second = source["fixed"]["mean"]["MRT"]
        if fixed is not None:
            policy = np.asarray(fixed["MRT"]["mean"])
    else:
        require(code == "OPT" and f in (5, 6, 7, 8), "fixed joint")
        require(full is not None, "frozen beam solution")
        a = np.asarray(full["lower"])
        measured = full["mean"]
        second = source["fixed"]["mean"]["OPT"]
        if fixed is not None:
            policy = np.asarray(fixed["OPT"]["mean"])
    require(len(a) == 50 and np.isfinite(a).all(), "layout count")
    return dict(source=float(np.mean(a)), se=interval(a)["se"],
                physical=float(np.mean(measured)),
                optimized=None if policy is None else float(np.mean(policy)),
                paired_se=None if policy is None else interval(policy-measured)["se"],
                alternative=None if second is None else float(np.mean(second)))


def rows_for(f, ref, root=HERE):
    rows = []
    def add(panel, name, x, **vals):
        key = (f, panel, name, round(x, 6))
        reference = ref.get(key)
        observed = vals.get("source")
        if reference is not None and observed is not None:
            vals.update(difference=observed-reference)
        rows.append(dict(figure=f, panel=panel, curve=name, x=x, reference=reference, **vals))

    def optional(name):
        if (root/(name+".json")).is_file():
            return read_file(root, name)
        return None

    if f in (3, 4):
        for k in (100, 6):
            rec = read_file(root, f"results/p-{k}-30")
            trace = rec["MRT" if f == 3 else "ZF"]["trace"]["curves"]
            values = trace["iid"]
            for i in range(1, 601):
                add(k, "MC", i, source=values["mean"][i], se=values["se"][i])
                add(k, "minorant", i, source=trace["lower"][i], alternative=trace["actual"][i])
    elif f <= 12:
        stage = final_selection(root)
        for label, pairs in axes(f).items():
            for x, key in pairs:
                data = read_file(root, f"results/{key}")
                alt = read_file(root, "results/pitch-"+key[2:]) if f in (9, 10) else None
                full = optional("beam-qt/"+key)
                mobile = optional("refined/"+key)
                fixed = optional("beams/"+key)
                schemes = METHODS[:2] if f in (9, 10) else METHODS[:4] if f in (11, 12) else METHODS
                for mode in schemes:
                    values = evaluate(f, mode, data, alt, full, mobile, fixed)
                    if mode.startswith("MA-") and mobile is not None:
                        name = mode[3:]
                        corrected = list(mobile[name]["mean"])
                        for i,row in stage.get((key,name),{}).items():
                            corrected[i] = row["rate"]
                        values["polished"] = float(np.mean(corrected))
                    add(label, mode, x, **values)
    elif f <= 16:
        mode = "MRT" if f in (13, 15) else "ZF"
        for db, pairs in axes(f).items():
            data = read_file(root, "results/"+pairs[0][1])[mode]["trace"]["curves"]
            for kernel in ("iid", "bessel"):
                v = data[kernel]
                for j in range(1, 601):
                    add(db, kernel, j, source=v["mean"][j], se=v["se"][j],
                        alternative=v["last"][j] if kernel == "bessel" else None)
    elif f in (17, 18):
        label, axis = ("user", "user_error") if f == 17 else ("antenna", "antenna_error")
        groups = read_file(root, "drift")["rows"]
        for n, key in [(6, "p-100-30"), (4, "k-4-40")]:
            [record] = [a for a in groups if a["key"] == key]
            legacy = read_rows(root, n)
            for mode in ("MRT", "ZF"):
                for r in record[mode]["rows"]:
                    row = legacy[r["index"]]
                    require(row[label] == r[axis], "position error scale")
                    v = row[mode][label]
                    add(n, mode, r[axis], source=v["mean"], se=v["se"],
                        paired_se=row[mode][label+"_gain"]["se"],
                        optimized=r["guarded"][label]["mean"],
                        alternative=r["nominal"][label]["mean"])
    else:
        n = 4 if f == 19 else 6
        q = read_file(root, f"grid/n{n}")
        historical = read_file(root,"grid/continuous")[str(n)]
        for name in ("MRT", "ZF"):
            base = np.asarray(historical[name]["mean"])
            updated = np.asarray(q[name]["mean"])
            a = interval(base)
            add(n, name+"_SCA", 3, source=a["mean"], se=a["se"],
                optimized=float(updated.mean()), paired_se=interval(updated-base)["se"])
            for r in q[name]["rows"]:
                a = interval(r["mean"])
                add(n, name+"_enumeration", r["D"], source=a["mean"], se=a["se"])
    keys = {(r["figure"], r["panel"], r["curve"], round(r["x"], 6)) for r in rows}
    require(len(rows) == len(keys) and {k for k in ref if k[0]==f} <= keys, "full axis pairing")
    return rows


def group_summary(rows):
    measured = [r for r in rows if r["reference"] is not None]
    differences = np.array([r["difference"] for r in measured])
    worst = int(abs(differences).argmax())
    return dict(count=len(measured), data=len(rows), mean_absolute=float(np.mean(abs(differences))),
                rms=float(np.sqrt(np.mean(differences**2))), maximum=float(abs(differences[worst])),
                within_0p001=int(np.sum(abs(differences) <= .001)),
                within_0p01=int(np.sum(abs(differences) <= .01)),
                within_0p1=int(np.sum(abs(differences) <= .1)), worst=measured[worst])


def summarize(root=HERE, strict=STRICT):
    ref = all_refs(strict)
    data, summary = {}, {}
    for f in range(3, 21):
        rows = rows_for(f, ref, root)
        data[f] = as_csv(rows)
        names = sorted({r["curve"] for r in rows})
        summary[str(f)] = dict(all=group_summary(rows),
                               methods={x: group_summary([r for r in rows if r["curve"] == x])
                                        for x in names})
    return data, summary


if __name__ == "__main__":
    tables, overview = summarize()
    for i, text in tables.items():
        require((HERE/"tables"/f"fig{i:02d}.csv").read_bytes() == text.encode(), f"figure {i}")
        s = overview[str(i)]["all"]
        print(i, s["count"], s["mean_absolute"], s["maximum"])
    require(overview == read_file(HERE, "comparisons"), "summary")
