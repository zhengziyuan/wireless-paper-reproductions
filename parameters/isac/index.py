"""Static index of the rotatable ISAC figure settings. Standard library only.

No solver import, no execution of model source. Values are read from the pinned
input and figure banks and checked against the independently specified grids.
"""
from __future__ import annotations

import argparse
import ast
import csv
from collections import Counter, defaultdict
import hashlib
import io
import json
import math
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parents[1] / "replay"
PAPER = "rotatable-isac"
POWER = (26, 28, 30, 32, 34)
WEIGHTS = tuple(i / 10 for i in range(1, 10)) + tuple(
    i * scale for scale in (1, 10, 100) for i in range(1, 10)) + (1000,)
NORMAL = {"Rot+Rot": (90, 90), "Rot+Fix": (90, 0), "Rot+None": (90, -1),
          "Fix+Rot": (0, 90), "Fix+Fix": (0, 0), "Fix+None": (0, -1)}
LIMITS = ("BS/90", "BS/45", "BS/0", "BS/no RIS", "RIS/45", "RIS/0")
CURVES_17 = tuple(name for name, pair in NORMAL.items() if pair[1] >= 0)
# The first three positions of a figure triplet are utility, rate and NMSE.
FAMILIES = {
    "power0": ((2, 4, 6), POWER, "dBm"),
    "power2": ((3, 5, 7), POWER, "dBm"),
    "array": ((8, 9, 10), tuple(range(4, 9)), "antennas"),
    "users": ((11, 12, 13), tuple(range(2, 7)), "users"),
    "range": ((14, 15, 16), tuple(range(0, 91, 9)), "deg"),
    "weights": ((17,), WEIGHTS, "weight"),
}
METRICS = ("utility", "rate", "nmse")
VERSIONS = (("joint", "", "settings.csv", "joint"),
            ("combined", "receiving/final/", "summary.csv", "final"),
            ("coupled", "receiving/coupled/", "settings.csv", "paired"))
EXTRA_CHARTS = {2, 4, 6, 8, 9, 10, 14, 15, 16}
DIMENSIONS = ((4, 2), (4, 3), (5, 3), (6, 3), (7, 3), (8, 3),
              (8, 2), (8, 4), (8, 5), (8, 6))


def need(ok, what):
    if not ok:
        raise ValueError(what)


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def number(x):
    z = float(x)
    need(math.isfinite(z), f"nonfinite number {x}")
    return z


def close(a, b):
    return math.isclose(number(a), number(b), abs_tol=1e-9, rel_tol=1e-11)


def plan(base):
    """Reconcile the grid, de-duplication order and the two historical controls."""
    run = json.loads((base / "run.json").read_bytes())
    need(run["configuration_columns"] == [
        "BS_x", "BS_y", "users", "b", "dBm", "rho", "BS_deg",
        "RIS_deg_minus_one_if_absent", "historical_rear"], "input columns")
    keys = {}
    ids = {}
    groups = {**FAMILIES, "rear-power": FAMILIES["power0"],
              "rear-array": FAMILIES["array"]}
    for name, (_, grid, _) in groups.items():
        for c in grid:
            for scheme in LIMITS if name == "range" else NORMAL:
                if name == "range":
                    bs, ris = dict(zip(LIMITS, ((c,90), (c,45), (c,0),
                                               (c,-1), (45,c), (0,c)),
                                       strict=True))[scheme]
                else:
                    bs, ris = NORMAL[scheme]
                x, y, k = ((1,c,3) if name in ("array","rear-array") else
                           (2,4,c) if name == "users" else (2,2,2))
                b = 0 if name in ("power0","array","rear-power","rear-array") else 2
                dbm = c if name in ("power0","power2","rear-power") else 30
                weight = c if name == "weights" else 10
                p = (x, y, k, b, dbm, weight, bs, ris, int(name.startswith("rear-")))
                keys[name, c, scheme] = ids.setdefault(p, len(ids))
    need(run["settings"] == [list(p) for p in ids] and len(ids) == 450, "physical settings")
    need(run["axes"] == [[*key, i] for key, i in keys.items()] and len(keys) == 468,
         "axis order or setting reuse")
    need([p[-1] for p in ids] == [0]*390 + [1]*60, "rear controls mixed in")
    return run, keys


def literals(path):
    """Read literal module constants without importing research code."""
    result = {}
    for n in ast.parse(path.read_bytes()).body:
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
            try:
                result[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, TypeError):
                pass
    return result


def anchors(path, expressions):
    # Whitespace-independent checks of the linked definitions in the frozen code.
    seen = {ast.dump(n) for n in ast.walk(ast.parse(path.read_bytes())) if isinstance(n, ast.expr)}
    for formula in expressions:
        need(ast.dump(ast.parse(formula, mode="eval").body) in seen,
             f"{path.name}: no longer contains {formula}")


def sources(base, kkt, run):
    c = literals(base / "channels.py")
    need((c["WAVE"], c["NOISE"], c["N"], c["DIMS"]) == (.1, .001, 36, DIMENSIONS),
         "wavelength, noise, RIS or input dimensions")
    p = literals(base / "plan.py")
    standard = {k: (a, -1 if b is None else b) for k, (a, b) in p["STANDARD"].items()}
    need(standard == NORMAL and p["SWEEP"] == LIMITS and p["POWERS"] == POWER, "methods")
    r = literals(base / "revised.py")
    need(r["FOUR"] == CURVES_17 and r["SIX"] == tuple(NORMAL) and r["SCAN"] == LIMITS and
         r["PANELS"] == {k:v[0] for k,v in FAMILIES.items()}, "figure groups")
    anchors(base / "plan.py", ("10.**((self.dbm-30)/10.)", "(1,c) if aperture else (2,4) if group=='users' else (2,2)",
            "3 if aperture else c if group=='users' else 2", "c if group=='weights' else 10",
            "[(c,90),(c,45),(c,0),(c,None),(45,c),(0,c)]", "range(0,91,9)",
            "group in ('array','rear-array')", "0 if group in ('power0','rear-power') or aperture else 2",
            "c if group in ('power0','power2','rear-power') else 30", "range(4,9)", "range(2,7)",
            "[j/10 for j in range(1,10)]+list(range(1,10))+list(range(10,100,10))+list(range(100,1001,100))"))
    anchors(base / "channels.py", ("WAVE/2", "np.arange(-180,181,36)", "np.arange(-45,46,18)",
            "(az>=18)&(az<=36)&(el>=18)&(el<=36)", "(az>=126)&(az<=144)&(el>=0)&(el<=18)",
            "np.array([2*np.pi,2*np.pi/3])", "(v[...,4:6]+1j*v[...,6:])*.05",
            "coeff[:,1]*.1", "(t[:,8:10]+1j*t[:,10:])*.05"))
    anchors(base / "model.py", ("[0.,0.,0.]", "[10.,0.,0.]", "(6,6)",
            "math.sqrt(2*(b+1))", "self.peak*np.maximum(0.,z)", "self.peak*(z>0.)",
            "np.radians(np.repeat([limits[0],limits[1] or 0],3))", "(b*self.cross)@herm(d)",
            "user.sum(2)+NOISE", "rate-self.rho*nmse", "(error*error).sum(1)/self.energy"))
    anchors(base / "experiments.py", ("Policy(outer=12)", "Refinement(steps=360)", "tuple(range(1,101))"))
    anchors(base / "design.py", ("np.concatenate([x.Wc,eye],axis=2)", "np.sqrt([2,3,5,7,11,13])",
                                "x.k*NOISE/x.watts", "np.ones((x.size,N),complex)"))
    blocks = run["profile"]["blocks"]
    first = run["profile"]["joint"]
    need([blocks[k] for k in ("outer", "beam", "phase", "angle", "poses", "threshold", "consecutive")]
         == [12,4,4,3,9,1e-5,3] and
         [first[k] for k in ("steps", "min_steps", "window", "relative")] == [360,8,4,1e-6],
         "primary budgets")
    joint = json.loads((kkt / "protocol.json").read_bytes())
    need([joint[k] for k in ("settings", "draws", "steps", "tolerance",
          "minimum_positive_overlap", "near_visibility")] == [390,100,140,1e-5,1e-14,2e-6],
         "joint protocol")
    matlab = re.sub(r"\s", "", (base / "make_paths.m").read_text(encoding="utf-8"))
    sequence = ("rng(20251021+id(s),'twister')", "Y=randn(m,k)+1i*randn(m,k)", "S=orth(Y)",
                "forj=1:2*k", "rand(1,4),randn(1,2),randn(1,2)", "rand(1,8),randn(1,2),randn(1,2)")
    pos = 0
    for part in sequence:
        pos = matlab.index(part, pos) + len(part)


def draws(base):
    folder = base / "draws"
    m = json.loads((folder / "summary.json").read_bytes())
    need(m["release"] == "2022b" and tuple((x["m"],x["k"]) for x in m["streams"]) == DIMENSIONS,
         "channel manifest")
    for bank in m["streams"]:
        M, K = bank["m"], bank["k"]
        name = f"m{M}k{K}.csv"
        raw = (folder / name).read_bytes()
        need(len(raw) == bank["bytes"] and hashlib.sha256(raw).hexdigest() == bank["sha256"], name)
        rows = list(csv.reader(io.StringIO(raw.decode("ascii"))))
        need(len(rows) == 100 and all(int(r[0]) == i and len(r) == 1+2*M*K+16*K+12
             for i, r in enumerate(rows, 1)), f"seed index or width: {name}")


def metadata(kkt, run):
    groups = {}
    for version, sub, table, _ in VERSIONS:
        states = read_csv(kkt / sub / table)
        points = read_csv(kkt / sub / "coordinates.csv")
        need(len(states) == 390 and len(points) == 706, version + " study extent")
        prefix = "final_" if version == "combined" else ""
        for i, r in enumerate(states):
            setting = run["settings"][i]
            b, dbm, rho = setting[3:6]
            need(int(r["id"]) == i and number(r["rho"]) == rho, f"{version} id {i}")
            if version != "joint":
                need(number(r["dbm"]) == dbm and int(r.get("b", r.get("exponent"))) == b,
                     f"{version} power/exponent {i}")
                before = ("previous_" if version == "combined" else "old_")
                parent = "joint" if version == "combined" else "combined"
                original, _, src = groups[parent]
                need(all(close(r[before+k], original[i][src+k]) for k in METRICS),
                     f"{version} parent scores {i}")
            if version == "joint":
                need(int(r["rate_count"]) == 100, f"draw count id {i}")
            if version == "coupled":
                need(int(r["channels"]) == 100, f"channel count id {i}")
            util, rate, err = (number(r[prefix+k]) for k in METRICS)
            need(close(util, rate-rho*err) and rate >= 0 and 0 <= err <= 1+1e-9, f"{version} metrics {i}")
        groups[version] = states, points, prefix
    return groups


def selection(kkt, run, meta):
    """Check labels, compatibility and power-change counts only, not optimality."""
    settings = run["settings"][:390]
    chosen = read_csv(kkt / "selection.csv")
    need(len(chosen) == 390 and list(chosen[0]) == ["id"] + [f"s{i}" for i in range(1,101)],
         "selection header")
    for i, row in enumerate(chosen):
        t = settings[i]
        other = scaled = 0
        need(int(row["id"]) == i, "selection id")
        for z in range(1,101):
            j = int(row[f"s{z}"])
            need(0 <= j < 390, "selected an auxiliary setting")
            s = settings[j]
            need(t[:4] == s[:4] and (t[7] == -1) == (s[7] == -1) and
                 t[6] >= s[6] and t[7] >= s[7], f"source {j} does not fit target {i}, draw {z}")
            other += i != j
            scaled += s[4] != t[4]
        record = meta["joint"][0][i]
        need((other,scaled) == (int(record["other"]), int(record["scaled"])), "transfer counts")


def plotted():
    for fig in range(2,18):
        axis, (figures, domain, _) = next((k,v) for k,v in FAMILIES.items() if fig in v[0])
        subset = LIMITS if axis == "range" else CURVES_17 if fig == 17 else NORMAL
        metric = "rate" if fig == 17 else METRICS[figures.index(fig)]
        for name in subset:
            for c in domain:
                yield fig, axis, c, name, metric


def verify_charts(kkt):
    for _, sub, _, tag in VERSIONS:
        for fig in range(2,18):
            if tag == "paired" and fig not in EXTRA_CHARTS:
                continue
            svg = kkt / sub / f"charts/{tag}-{fig:02}.svg"
            first = svg.read_text(encoding="utf-8")
            heading = f"Figure {fig} " if tag == "paired" else f"Fig. {fig:02} "
            need("<title>"+heading in first and "</svg>" in first, str(svg))
            if fig == 17:
                need("Lower error to the right" in first, str(svg)+" trade-off axis")


def ordinate(meta, i, line, key, rho):
    xs = {}
    fig, axis, c, name, metric = key
    for version, (states, rows, prefix) in meta.items():
        p = rows[line-2]
        context = f"{version} coordinate line {line}"
        need((int(p["figure"]), p["axis"], number(p["coordinate"]), p["scheme"], p["quantity"]) == key
             and int(p["id"]) == i and number(p["rho"]) == rho and int(p["channels"]) == 100,
             context + " label")
        t = states[i]
        x = t[prefix+"nmse"] if fig == 17 else c
        x_se = t[prefix+"nmse_se"] if fig == 17 else 0
        need(close(p["x"], x) and close(p["x_se"], x_se) and close(p["y"], t[prefix + metric])
             and close(p["y_se"], t[prefix+metric+"_se"]), context+" value or SE")
        if version == "coupled":
            before = meta["combined"][1][line-2]
            need(close(p["old_x"], before["x"]) and close(p["old_y"], before["y"]) and
                 int(p["adopted"]) == int(t["adopted"]), context + " baseline")
            if fig not in EXTRA_CHARTS:
                need(int(p["adopted"]) == 0, context+" unexpected paired curve")
        else:
            need(all(close(p[q], t[prefix+q]) for q in METRICS), context+" metric triplet")
        xs[version + "_x"] = p["x"]
    return xs


def build(replay: Path):
    root = Path(replay) / "origins"
    base, kkt = root / "isac", root / "isac-kkt"
    run, keys = plan(base)
    sources(base, kkt, run)
    draws(base)
    meta = metadata(kkt, run)
    selection(kkt, run, meta)
    verify_charts(kkt)

    visible = list(plotted())
    # The two direct schemes are evaluated at every weight but not drawn in 17.
    controls = [(17,"weights",c,name,"") for name in NORMAL if name not in CURVES_17
                for c in WEIGHTS]
    refs = defaultdict(set)
    count = Counter()
    for f, a, c, name, _ in visible:
        i = keys[a, c, name]
        refs[i].add(f)
        count[i] += 1
    need((len(visible),len(controls),len(refs)) == (706,74,318), "indexed coverage")
    result = []
    for line, item in enumerate(visible + controls, 2):
        f, a, c, name, metric = item
        i = keys[a, c, name]
        nx, ny, k, b, dbm, rho, bs, ris, rear = run["settings"][i]
        M = nx*ny
        need(rear == 0 and (M,k) in DIMENSIONS, "non-primary or absent draw")
        x = ordinate(meta, i, line, item, rho) if metric else {
            v+"_x":"" for v, *_ in VERSIONS}
        prior_figs = "|".join(str(n) for n in sorted(refs[i]))
        unit = FAMILIES[a][2]
        result.append(dict(
            paper=PAPER, figure=f, row_kind="point" if metric else "unplotted_weight",
            axis=a, coordinate=c, coordinate_unit=unit, scheme=name, id=i,
            BS_x=nx, BS_y=ny, M=M, K=k, streams=k+M, b=b, peak_power_gain=2*(b+1),
            dBm=dbm, total_W=format(10**((dbm-30)/10), ".12g"), noise_W="0.001", rho=rho,
            BS_deg=bs, RIS_deg=ris, RIS_elements=36 if ris >= 0 else 0,
            wavelength_m="0.1", spacing_m="0.05", pattern_samples=66, target_samples=2,
            draws=100, bank=f"origins/isac/draws/m{M}k{k}.csv",
            x_quantity=("nmse" if f==17 else a) if metric else "",
            x_unit=("ratio" if f==17 else unit) if metric else "",
            quantity=metric, y_unit={"utility":"score","rate":"bit/s/Hz","nmse":"ratio","":""}[metric],
            **x, settings_line=i+2, coordinates_line=line if metric else "",
            points_for_id=count[i], figures_for_id=prior_figs,
            joint_svg=f"joint-{f:02}.svg" if metric else "",
            combined_svg=f"final-{f:02}.svg" if metric else "",
            coupled_svg=f"paired-{f:02}.svg" if f in EXTRA_CHARTS else ""))
    need({r["id"] for r in result} == set(range(390)), "missing main setting")
    return result


def as_csv(rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()


def verify_index(rows, published):
    want = as_csv(rows)
    if published != want:
        for i, (a, b) in enumerate(zip(want.splitlines(), published.splitlines()), 1):
            need(a == b, f"settings.csv line {i} differs from the replay grid")
        raise ValueError("settings.csv length, order or line endings differ")


def summary(rows):
    return dict(paper=PAPER, figures=len({r["figure"] for r in rows}),
                points=sum(r["row_kind"] == "point" for r in rows),
                controls=sum(r["row_kind"] == "unplotted_weight" for r in rows),
                settings=len({r["id"] for r in rows}),
                plotted_settings=len({r["id"] for r in rows if r["row_kind"] == "point"}),
                channel_banks=len({r["bank"] for r in rows}), rows=len(rows))


def check(replay: Path = DEFAULT):
    """Reconstruct and validate the index. Reads only source files and tables."""
    rows = build(Path(replay))
    verify_index(rows, (HERE / "settings.csv").read_text(encoding="utf-8"))
    return summary(rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--replay", type=Path, default=DEFAULT, help="path to the replay tree")
    cli.add_argument("--output", type=Path, help="generate the full CSV under a new filename")
    cli.add_argument("--figure", type=int, choices=range(2,18))
    cli.add_argument("--scheme", help="e.g. Rot+Rot or BS/45")
    cli.add_argument("--coordinate", type=float, help="sweep input (rho for figure 17)")
    cli.add_argument("--id", type=int, choices=range(390), metavar="ID")
    args = cli.parse_args()
    rows = build(args.replay)
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="") as file:
            file.write(as_csv(rows))
    else:
        verify_index(rows, (HERE / "settings.csv").read_text(encoding="utf-8"))
    filters = {k: v for k, v in vars(args).items()
               if k in ("figure", "scheme", "coordinate", "id") and v is not None}
    if not filters:
        print(json.dumps(summary(rows)))
    else:
        selected = [r for r in rows if all(r[k] == v for k,v in filters.items())]
        if not selected:
            cli.error("no matching setting")
        print("fig input scheme id BS K b dBm rho BS_deg RIS_deg table_line joint_x combined_x coupled_x")
        for r in selected:
            print("{figure} {coordinate} {scheme} {id} {BS_x}x{BS_y} {K} {b} {dBm} {rho} "
                  "{BS_deg} {RIS_deg} {coordinates_line} {joint_x} {combined_x} {coupled_x}"
                  .format(**r) if r["row_kind"] == "point" else
                  "{figure} {coordinate} {scheme} {id} {BS_x}x{BS_y} {K} {b} {dBm} {rho} "
                  "{BS_deg} {RIS_deg} unplotted".format(**r))


if __name__ == "__main__":
    main()
