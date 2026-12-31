"""Decode the existing graphical readings independently of the optimizers."""
from __future__ import annotations
import json
from pathlib import Path

from channels import require
from archive import rx

STRICT = Path(rx.__file__).resolve().parent
METHODS = ("MA-MRT", "MA-ZF", "FPA-MRT", "FPA-ZF", "FPA-OPT")


def reference_inputs(parent=STRICT):
    names = ["fig03/reference", "fig04/reference", "power-rows", "fig07/source",
             "fig08/source", "fig09/area-source", "fig10/area-source",
             "fig11/source", "fig12/area-source", "models/vectors"]
    return [parent/(name+".json") for name in names]


def all_refs(parent=STRICT):
    d = {}
    for path in reference_inputs(parent):
        d[path.relative_to(parent).as_posix()] = json.loads(path.read_bytes())
    refs = {}

    def add(f, panel, curve, x, y):
        key = (int(f), int(panel), str(curve), float(x))
        require(key not in refs, "duplicate graphical abscissa")
        refs[key] = float(y)

    for f in (3, 4):
        z = d[f"fig0{f}/reference.json"]["reference"]
        for name, (x, y) in z.items():
            curve, k = name.split("_kappa")
            for a, b in zip(x, y):
                require(abs(a-round(a)) < .01, "convergence index")
                add(f, int(k), "MC" if curve == "actual_ergodic" else "minorant", round(a), b)
    for r in d["power-rows.json"]:
        if r["lane"] == "python":
            add(r["figure"], 6, r["method"], r["dbm"], r["reference"])
    for f in (7, 8, 9, 10, 11, 12):
        short = f in (7, 8, 11)
        path = f"fig{f:02d}/" + ("source.json" if short else "area-source.json")
        for s in d[path]["readings" if short else "curves"]:
            if f in (7, 8):
                curve = s["label"]
                panel = 6 if f == 7 else 4
            elif f in (9, 10):
                curve, panel = s["label"].split(":kappa")
            else:
                curve, panel = s["label"].split(" N=")
            require(curve in METHODS, "scheme")
            for a, b in zip(s["x"], s["y"]):
                x = round(a, 1)
                require(abs(x-a) < .002, "scan index")
                add(f, panel, curve, x, b)
    for name, r in d["models/vectors.json"]["figures"].items():
        f = int(name)
        lo, hi = r["rates"]
        y0, y1 = r["vertical_units"]
        for method, values in r["ordinates"].items():
            if f <= 16:
                panel, kernel = method.split("dB_")
                curve = "iid" if kernel == "iid" else "bessel"
            elif f <= 18:
                curve, panel = method.split("_N")
            else:
                panel, curve = (4 if f == 19 else 6), method
            for i, v in enumerate(values):
                x = r["x_start"]+r["x_step"]*i
                add(f, panel, curve, round(x, 6), lo+(hi-lo)*(v-y0)/(y1-y0))
    count = [sum(int(k[0] == f) for k in refs) for f in range(3, 21)]
    require(count == [8,2400,45,45,55,55,36,36,48,48,3600,3600,3600,3600,
                      204,204,34,22], f"graphical coverage {count}")
    return refs
