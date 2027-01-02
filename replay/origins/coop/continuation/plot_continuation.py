"""Replot the verified adjacent-budget control. Standard library only.

This file reads the two published CSV tables. It does not run either solver.
"""
from collections import defaultdict
from csv import DictReader
from html import escape
import math
from pathlib import Path
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"updated"
METHODS = ("AP-NoRIS", "AP-AO", "MR-S-NoRIS", "MR-S-PA", "MR-S-TS",
           "MR-TTS-NoRIS", "MR-TTS-PA", "MR-TTS-TS")
INK, SLATE, SOFT, HAIR = "#102b3e", "#435d72", "#f3f7f8", "#dde6e9"
GREEN, ORANGE = "#006b5f", "#b74719"
WIDTH, HEIGHT = 1344, 1120


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def close(x, y):
    return math.isclose(float(x), float(y), rel_tol=1.e-10, abs_tol=1.e-10)


def grid(figure):
    if figure < 4:
        return list(range(16 if figure == 2 else 19))
    return [i/100 for i in range(1, 13)]


def rows(p):
    with p.open(encoding="utf-8", newline="") as f:
        return list(DictReader(f))


def validate(root=BASE):
    active, source = {}, {}
    for r in rows(root/"curves.csv"):
        if int(r["figure"]) not in (2, 3, 4, 5):
            continue
        key = int(r["figure"]), float(r["x"]), r["scheme"]
        require(key not in source, "duplicate baseline")
        users = [float(r["sinr_"+str(j)]) for j in range(1, 7)]
        require(all(v>0. and math.isfinite(v) for v in users) and close(min(users), r["minimum"])
                and close(r["minimum"], r["value"]),
                "baseline is the minimum over six users")
        source[key] = r
    for r in rows(root/"continuation.csv"):
        key = int(r["figure"]), float(r["x"]), r["method"]
        require(key not in active, "duplicate trial")
        active[key] = r
    expected = {(f, x, m) for f in (2, 3, 4, 5) for x in grid(f) for m in METHODS}
    require(set(active) == set(source) == expected and len(expected)==472, "paired sweep")
    groups = defaultdict(list)
    extra, changed = 0, 0
    for f, x, m in sorted(expected):
        r = active[f, x, m]
        s = source[f, x, m]
        require(s["case"] == r["case"] and close(r["fresh"], s["minimum"]), "case and beam")
        require((s["layout"], s["rows"], s["columns"], s["cells"]) == ("MSC","4","4","25"),
                "satellite array and surface")
        require(int(s["leo_db"]) == (20 if f in (2, 4) else 0)
                and int(s["ground_db"]) == (int(s["leo_db"]) if f < 4 else 10), "Rician factors")
        require(close(s["watts"], 10**(x/10) if f<4 else 50)
                and close(s["limit"], .06 if f<4 else x), "resource axis")
        require(0. <= float(s["max_power"]) <= float(s["watts"])+1.e-7
                and 0. <= float(s["gt"]) <= float(s["limit"])+1.e-8, "baseline limits")
        fresh, kept, gain = map(float, (r["fresh"], r["retained"], r["gain"]))
        require(math.isfinite(kept) and kept >= fresh > 0. and close(kept-fresh, gain), "nonnegative improvement")
        series = groups[f, m]
        if not series:
            require(all(not r[k] for k in ("previous_phase", "trial", "trial_bound", "trial_gap",
                                          "trial_certified", "trial_watts", "trial_gt", "dense_error")),
                    "first budget")
            take = False
        else:
            extra += 1
            trial = float(r["trial"])
            previous = series[-1]
            require(r["previous_phase"]==previous["phase"], "propagated phase source")
            require(int(r["trial_certified"]) == 1 and trial > 0.
                    and -1.e-8 <= float(r["trial_bound"])-trial <= 1.e-6*max(1., trial)
                    and -1.e-8 <= float(r["trial_gap"]) < 1.e-6 and 0. <= float(r["dense_error"]) < 1.e-6,
                    "fixed-phase certificate")
            require(0. <= float(r["trial_watts"]) <= float(s["watts"])+1.e-7 and
                    0. <= float(r["trial_gt"]) <= float(s["limit"])+1.e-8, "physical checks")
            require(kept >= previous["kept"]-1.e-6*max(1., previous["kept"]), "monotonic control")
            take = trial > fresh + 1.e-9*max(1., fresh)
            require(not (take and m.endswith("NoRIS")), "direct control")
            changed += int(take)
        require(close(kept, float(r["trial"]) if take else fresh), "selected value")
        require(r["selected_phase"] == (r["previous_phase"] if take else r["case"]), "selected phase")
        series.append(dict(x=x, case=r["case"], phase=r["selected_phase"], fresh=fresh,
                           kept=kept, gain=gain, take=take))
    require((extra, changed) == (440, 84), "verified trial and selection counts")
    return groups


def ceiling(value):
    require(value>0., "positive extent")
    unit = 10.**math.floor(math.log10(value))
    return next(n*unit for n in (1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9, 10, 12) if n*unit>value)


def fmt(v):
    return f"{v:.4g}"


class Page:
    def __init__(self, title, detail):
        self.data = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" '
                     f'viewBox="0 0 {WIDTH} {HEIGHT}">', f'<title>{escape(title)}</title>',
                     f'<desc>{escape(detail)}</desc>',
                     '<rect width="100%" height="100%" fill="white"/>',
                     '<g font-family="DejaVu Sans,Segoe UI,sans-serif">']

    def text(self, x, y, value, size=14, color=INK, bold=False, anchor="start"):
        self.data.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" '
                         f'font-weight="{700 if bold else 400}" fill="{color}" '
                         f'text-anchor="{anchor}">{escape(str(value))}</text>')

    def line(self, x, y, u, v, col=HAIR, w=1.2, dash="none"):
        self.data.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" fill="none" '
                         f'stroke="{col}" stroke-width="{w}" stroke-dasharray="{dash}"/>')

    def rect(self, x, y, w, h, color):
        self.data.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{color}"/>')

    def dot(self, x, y, color, solid, r=3.4):
        fill = color if solid else "white"
        self.data.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.1f}" fill="{fill}" '
                         f'stroke="{color}" stroke-width="1.5"/>')

    def result(self):
        return "".join(self.data+["</g></svg>\n"])


def figure(groups, f):
    k = 20 if f in (2, 4) else 0
    label = "Power per satellite (dBW)" if f<4 else "Interference limit / noise power"
    title = ("Reusing RIS phases at a higher satellite power" if f<4 else
             "Reusing RIS phases at a higher interference limit")
    setting = (f"Satellite and ground factors {k} dB    /    Interference limit 0.06 × noise power" if f<4 else
               f"Satellite factor {k} dB    /    Ground factor 10 dB    /    50 W per satellite")
    desc = "Minimum linear SINR across all six users. The previous phase competes after power reallocation."
    c = Page(title, desc)
    xx = grid(f)
    rows = [r for m in METHODS for r in groups[f, m]]
    choices = sum(r["take"] for r in rows)
    maximum = ceiling(max(r["kept"] for r in rows))
    c.text(34, 43, f"{f:02d}   /   {title}", 27, bold=True)
    c.text(34, 75, setting, 16, SLATE)
    c.text(1306, 43, f"{choices} of {len(rows)-8} trials kept", 18, GREEN, True, "end")
    c.line(34, 113, 73, 113, SLATE, 2., "6 3")
    c.dot(53, 113, SLATE, False, 4.)
    c.text(86, 119, "Fresh solve", 16, SLATE, True)
    c.line(278, 113, 317, 113, GREEN, 2.)
    c.dot(298, 113, GREEN, True, 2.)
    c.text(330, 119, "Retained minimum SINR", 16, GREEN, True)
    c.rect(662, 104, 12, 16, ORANGE)
    c.text(686, 119, "Gain over fresh solve", 16, ORANGE, True)
    c.text(1306, 119, "Six users    /    Minimum only    /    Linear units", 15, SLATE, True, "end")
    c.line(32, 141, 1312, 141)
    for left, caption in ((34,"Policy"), (247,"Weakest-user SINR"), (806,"Gain   /   row-specific scale"),
                           (1198, "Peak gain")):
        c.text(left, 171, caption, 15, bold=True)
    for j, m in enumerate(METHODS):
        series = groups[f,m]
        top = 193+j*96
        bottom = top+67
        if j%2==0:
            c.rect(24, top-14, 1296, 94, SOFT)
        c.text(34, top+30, m, 16, INK, True)
        take = sum(q["take"] for q in series)
        c.text(34, top+52, f"{take} / {len(series)-1} kept", 13, SLATE)
        gain = max(q["gain"] for q in series)
        upper = ceiling(gain) if gain>0. else 1.
        best = max(series, key=lambda r:r["gain"])
        c.text(1198, top+29, fmt(gain), 16, ORANGE if gain else SLATE, True)
        if gain:
            c.text(1198, top+51, "at "+fmt(best["x"]), 13, SLATE)
        def xleft(x):
            return 247+450*(x-xx[0])/(xx[-1]-xx[0])
        def xright(x):
            return 806+341*(x-xx[0])/(xx[-1]-xx[0])
        def y(v):
            return bottom-67*v/maximum
        for left, w, high in ((247,450,maximum), (806,341,upper)):
            c.line(left, bottom, left+w, bottom)
            if left==247 or gain:
                c.line(left, top, left+w, top)
                c.text(left-10, top+5, fmt(high), 12, SLATE, anchor="end")
            c.text(left-10, bottom+4, "0", 12, SLATE, anchor="end")
        for x in xx:
            for xfun in (xleft, xright):
                c.line(xfun(x), bottom, xfun(x), bottom+4, SLATE, .8)
        for a,b in zip(series,series[1:]):
            c.line(xleft(a["x"]), y(a["fresh"]), xleft(b["x"]), y(b["fresh"]), SLATE, 2., "6 3")
            c.line(xleft(a["x"]), y(a["kept"]), xleft(b["x"]), y(b["kept"]), GREEN, 1.8)
        if not gain:
            c.text(976, top+39, "No change", 14, SLATE, anchor="middle")
        for q in series:
            x = q["x"]
            tooltip = (f"{m} at {x:g}  |  fresh {q['fresh']:.9g}  |  retained {q['kept']:.9g}  |  "
                       f"gain {q['gain']:.9g}  |  selected {q['phase']}")
            c.data.append(f'<g data-cell="{m}-{x:g}"><title>{escape(tooltip)}</title>')
            c.dot(xleft(x), y(q["fresh"]), SLATE, False, 3.9)
            c.dot(xleft(x), y(q["kept"]), GREEN, True, 1.7)
            if q["take"]:
                height = 67*q["gain"]/upper
                c.rect(xright(x)-4.5, bottom-height, 9, height, ORANGE)
                c.dot(xright(x), bottom-height, ORANGE, True, 2.)
            c.data.append('</g>')
    ticks = [x for x in xx if x%3==0] if f < 4 else [.01, .03, .06, .09, .12]
    for side, mid in ((xleft, 472), (xright, 976)):
        for x in ticks:
            c.text(side(x), 964, fmt(x), 14, SLATE, anchor="middle")
        c.text(mid, 992, label, 15, bold=True, anchor="middle")
    c.line(32, 1017, 1310, 1017)
    c.text(34, 1046, "At the new budget, reallocate power at the last retained phase. Direct links repeat the power solve with no RIS.", 16)
    c.text(34, 1073, "The first point has no earlier phase. Subsequent points keep a trial only when it improves the minimum SINR.", 15, SLATE)
    c.text(34, 1098, "The left scale is shared within this figure. Each gain row uses its own scale. Orange dots mark retained trials.", 15, SLATE)
    return c.result()


def build():
    groups = validate()
    return {f"figure-{f:02d}.svg": figure(groups,f) for f in range(2,6)}


def verify():
    for fig,(name, text) in enumerate(build().items(), 2):
        tree = ElementTree.fromstring(text)
        require(tree.tag.endswith("svg"), name)
        cells = {z.attrib["data-cell"] for z in tree.iter() if "data-cell" in z.attrib}
        expected = {f"{m}-{x:g}" for m in METHODS for x in grid(fig)}
        require(sum("data-cell" in z.attrib for z in tree.iter()) == len(expected), "point count")
        require(cells == expected and (HERE/name).read_bytes()==text.encode("utf-8"), name)
        print(name, len(cells), "minimum-SINR points")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    a = parser.parse_args()
    if a.write:
        a.write.mkdir(exist_ok=True, parents=True)
        for name,text in build().items():
            with (a.write/name).open("x", encoding="utf-8", newline="\n") as f:
                f.write(text)
    else:
        verify()
