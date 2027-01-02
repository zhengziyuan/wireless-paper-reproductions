"""Offline panels generated from simulated primary rates and held-out checks."""
from __future__ import annotations

import json
from html import escape
import math

from channels import HERE, require

INK = "#18384c"
TEXT = "#455d68"
GRID = "#dbe5e7"
GREEN = "#007362"
BLUE = "#245b9a"
RED = "#b14c30"
PURPLE = "#744995"
BROWN = "#966a13"
PALETTE = (GREEN, BLUE, RED, PURPLE, BROWN)


def read(source, f):
    from curves import csv_rows
    rows = csv_rows(source[f"fig{f:02d}"])
    return [(int(r["panel"]),r["curve"],float(r["x"]),float(r["value"])) for r in rows]


def pairs(rows,group,label):
    return [(x,y) for p,l,x,y in rows if p==group and l==label]


def lane(values,colour,dashed=False):
    return dict(values=values,colour=colour,dashed=dashed)


class Frame:
    def __init__(self, title, subtitle, footer, count):
        self.count = count
        self.h = 596 if count == 2 else 964
        self.out = [
            '<svg xmlns="http'+'://www.w3.org/2000/svg" width="1240" '
            f'height="{self.h}" viewBox="0 0 1240 {self.h}">',
            f'<title>{escape(title)}</title><desc>{escape(subtitle+" "+footer)}</desc>',
            '<rect width="100%" height="100%" fill="white"/>',
            '<g font-family="DejaVu Sans,Segoe UI,sans-serif">',
        ]
        self.text(36, 43, title, 26, INK, bold=True)
        self.text(36, 72, subtitle, 16)
        self.line(34, self.h-50, 1206, self.h-50, GRID)
        self.text(36, self.h-20, footer, 15)

    def text(self, x, y, s, size=14, colour=TEXT, align="start", bold=False):
        self.out.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{colour}" '
                        f'font-weight="{700 if bold else 400}" text-anchor="{align}">{escape(str(s))}</text>')

    def line(self, x, y, a, b, c, width=1., dash=False):
        style = ' stroke-dasharray="7 5"' if dash else ''
        if dash=="dotted": style = ' stroke-dasharray="2 6"'
        self.out.append(f'<path d="M{x:.2f} {y:.2f}L{a:.2f} {b:.2f}" fill="none" '
                        f'stroke="{c}" stroke-width="{width:.2f}"{style}/>')

    def legend(self, items):
        widths = [53+8.95*len(name) for name, colour, dash in items]
        require(sum(widths) < 1170, "legend width")
        x = 36
        for (name, colour, dash), width in zip(items, widths):
            self.line(x, 106, x+29, 106, colour, 2.9, dash)
            self.text(x+37, 111, name, 14, colour, bold=True)
            x += width
        self.line(34, 131, 1206, 131, GRID)

    def panel(self, index, title, xlabel, series, xticks, yticks):
        x0 = 82+600*(index % 2)
        y0 = 193+361*(index//2)
        w = 514
        h = 278 if self.count == 2 else 258
        left, right = xticks[0], xticks[-1]
        bottom, top = yticks[0], yticks[-1]
        def X(x):
            require(left-1e-8 <= x <= right+1e-8, f"x axis {title} {x}")
            return x0+(x-left)/(right-left)*w
        def Y(y):
            require(bottom-1e-8 <= y <= top+1e-8, f"y axis {title} {y}")
            return y0+h-(y-bottom)/(top-bottom)*h
        self.text(x0-48, y0-24, title, 18, INK, bold=True)
        for t in yticks:
            y = Y(t)
            self.line(x0, y, x0+w, y, GRID)
            self.text(x0-12, y+5, f"{t:g}", align="end")
        for t in xticks:
            x = X(t)
            self.line(x, y0+h, x, y0+h+5, TEXT)
            self.text(x, y0+h+23, f"{t:g}", align="middle")
        self.line(x0, y0, x0, y0+h, TEXT, 1.2)
        self.line(x0, y0+h, x0+w, y0+h, TEXT, 1.2)
        self.text(x0+w/2, y0+h+48, xlabel, 15, INK, "middle")
        for a in series:
            require(a["values"], f"series {title}")
            co = a["colour"]
            pts = [(X(x), Y(y)) for x, y in a["values"]]
            path = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
            style = ' stroke-dasharray="7 5"' if a["dashed"] else ""
            if a["dashed"]=="dotted":
                style = ' stroke-dasharray="2 6"'
            self.out.append(f'<polyline points="{path}" stroke="{co}" stroke-width="2.55" '
                            f'stroke-linecap="round" stroke-linejoin="round" fill="none"{style}/>')
            if len(pts) <= 25 and not all(y==pts[0][1] for _,y in pts):
                for x,y in pts:
                    self.out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.3" fill="white" '
                                    f'stroke="{co}" stroke-width="2.0"/>')

    def interval_panel(self, index, title, categories, groups, unit):
        """Two rows per setting. Only paired layout errors enter the bars."""
        x0 = 195+596*(index % 2)
        y0 = 196+361*(index//2)
        width, height = 385, 252
        yend = y0+height
        values = []
        for group,colour in groups:
            for item in group:
                values.extend([item["mean"]-2*item["se"],item["mean"]+2*item["se"]])
        lower, upper = min(values+[0.]),max(values+[0.])
        step = unit
        while (upper-lower)/step > 5.5:
            step *= 2
        limits = [math.floor((lower-.03*step)/step),math.ceil((upper+.03*step)/step)]
        def X(z):
            return x0+width*(z/step-limits[0])/(limits[1]-limits[0])
        self.text(x0-160,y0-26,title,18,INK,bold=True)
        for j in range(limits[0],limits[1]+1):
            x = X(j*step)
            self.line(x,y0,x,yend,INK if not j else GRID,1.4 if not j else 1.)
            self.text(x,yend+22,f"{j*step:g}",align="middle")
        self.line(x0,yend,x0+width,yend,TEXT)
        for j,name in enumerate(categories):
            mid = y0+(j+.5)*height/len(categories)
            self.text(x0-13,mid+4,name,13,INK,"end")
            for i,(items,col) in enumerate(groups):
                v = items[j]
                y = mid+6*(2*i-1)
                left = X(v["mean"]-2*v["se"])
                right = X(v["mean"]+2*v["se"])
                self.line(left,y,right,y,col,2.)
                self.line(left,y-4,left,y+4,col,1.6)
                self.line(right,y-4,right,y+4,col,1.6)
                self.out.append(f'<circle cx="{X(v["mean"]):.2f}" cy="{y:.2f}" '
                                f'r="4" stroke="{col}" stroke-width="2" fill="white"/>')

    def close(self):
        for item in self.out:
            require("nan" not in item.lower() and "inf." not in item.lower(), "plot numbers")
        return "".join(self.out+["</g></svg>\n"])


def fit(series, unit):
    values = [y for a in series for x, y in a["values"]]
    lo = math.floor((min(values)-.15*unit)/unit)
    hi = math.ceil((max(values)+.15*unit)/unit)
    return [unit*i for i in range(lo, hi+1)]


def convergence(source):
    a = Frame("MA   /   Sequential positioning over 600 sweeps",
              "Figs. 3–4    ·    6 antennas, 5 users    ·    1 W    ·    bit/s/Hz",
              "Every sweep executes six sequential moves. The log-rate estimate uses all ten draws per layout.", 4)
    a.legend([("Simulated log rate", GREEN, False), ("Last minorant", BLUE, False),
              ("Updated criterion", PURPLE, True)])
    for f in (3,4):
        r = read(source,f)
        for j,k in enumerate((6,100)):
            name = "MRT" if f==3 else "ZF"
            lines = [lane(pairs(r,k,"MC"),GREEN),lane(pairs(r,k,"minorant"),BLUE),
                     lane(pairs(r,k,"statistical"),PURPLE,True)]
            a.panel(2*(f-3)+j,f"Fig. {f}   ·   {name},  κ = {k}","Completed sweep",lines,
                    [1,100,200,300,400,500,600],fit(lines,2 if f==3 else 4))
    return a.close()


def main_curves(source,first):
    power = first==5
    title = "Transmit power" if power else "Rician factor"
    subtitle = ("Figs. 5–6    ·    6 antennas, 5 users" if power else "Figs. 7–8    ·    1 W")
    a = Frame("MA   /   "+title,subtitle+"    ·    bit/s/Hz",
              "Joint placement uses slow statistics. Fixed beams retain feasible candidates. Fixed ZF uses nonnegative water filling.", 2)
    labels = ["MA-MRT","MA-ZF","FPA-MRT","FPA-ZF","FPA-OPT"]
    names = labels[:4]+["FPA joint"]
    a.legend([(k,c,k.startswith("FPA")) for k,c in zip(names,PALETTE)])
    for j in range(2):
        f = first+j
        r = read(source,f)
        group = 6 if f!=8 else 4
        heading = (f"Fig. {f}   ·   κ = {100 if f==5 else 6}" if power
                   else f"Fig. {f}   ·   N = {group}, M = {group-1}")
        lines = [lane(pairs(r,group,k),c,k.startswith("FPA")) for k,c in zip(labels,PALETTE)]
        a.panel(j,heading,"Transmit power (dBm)" if power else "Rician factor (dB)",lines,
                list(range(9,34,3)) if power else list(range(-20,31,5)),fit(lines,5))
    return a.close()


def area(source):
    a = Frame("MA   /   Motion region and initial pitch",
              "Figs. 9–10    ·    1 W    ·    bit/s/Hz",
              "Both the aperture and the spread start vary with A. The decision uses only channel statistics.",4)
    a.legend([("MA-MRT",GREEN,False),("MA-ZF",BLUE,False)])
    for f in (9,10):
        n = 6 if f==9 else 4
        r = read(source,f)
        for j,k in enumerate((100,6)):
            lines = [lane(pairs(r,k,code),c) for code,c in zip(["MA-MRT","MA-ZF"],[GREEN,BLUE])]
            a.panel(2*(f-9)+j,f"Fig. {f}   ·   N = {n}, M = {n-1}, κ = {k}","A (wavelengths)",
                    lines,[i/10 for i in range(5,14)],fit(lines,5))
    return a.close()


def users(source):
    a = Frame("MA   /   User loading","Figs. 11–12    ·    1 W    ·    bit/s/Hz",
              "Fixed MRT retains the better feasible power allocation on each channel. Fixed ZF uses water filling.",4)
    labels = ["MA-MRT","MA-ZF","FPA-MRT","FPA-ZF"]
    a.legend([(k,c,k.startswith("FPA")) for k,c in zip(labels,PALETTE)])
    for f in (11,12):
        k = 100 if f==11 else 6
        r = read(source,f)
        for j,n in enumerate((6,8)):
            lines = [lane(pairs(r,n,code),c,code.startswith("FPA")) for code,c in zip(labels,PALETTE)]
            a.panel(2*(f-11)+j,f"Fig. {f}   ·   N = {n}, κ = {k}","Users",
                    lines,list(range(1,n)),fit(lines,5))
    return a.close()


def correlation(source):
    a = Frame("MA   /   Sensitivity to spatial correlation",
              "Figs. 13–16    ·    5 users    ·    1 W    ·    bit/s/Hz",
              "Paired trajectories and Gaussian fields. Each mean uses all ten fading draws per layout.",4)
    a.legend([(f"{k} dB",c,False) for k,c in zip((5,10,15),[RED,BLUE,GREEN])]+[
              ("Independent",INK,False),("Bessel",INK,True),("Sinc",INK,"dotted")])
    for f in range(13,17):
        n = 8 if f<=14 else 6
        name = "MRT" if f%2 else "ZF"
        r = read(source,f)
        lines = []
        for db,c in zip((5,10,15),[RED,BLUE,GREEN]):
            lines += [lane(pairs(r,db,"iid"),c),lane(pairs(r,db,"bessel"),c,True),
                      lane(pairs(r,db,"sinc"),c,"dotted")]
        a.panel(f-13,f"Fig. {f}   ·   {name}, N = {n}","Completed sweep",lines,
                [1,100,200,300,400,500,600],fit(lines,2 if f%2 else 3))
    return a.close()


def errors(source):
    a = Frame("MA   /   Position estimates and actuator errors",
              "Figs. 17–18    ·    20 dB    ·    1 W    ·    bit/s/Hz",
              "Fig. 17 uses noisy locations for design. Fig. 18 reserves ±0.05 wavelengths on both axes. Instantaneous beams update in both.",4)
    a.legend([("MRT",GREEN,False),("ZF",BLUE,False)])
    for f in (17,18):
        r = read(source,f)
        for j,n in enumerate((6,4)):
            lines = [lane(pairs(r,n,code),c) for code,c in zip(["MRT","ZF"],[GREEN,BLUE])]
            x = [i/(10 if f==17 else 200) for i in range(11)]
            a.panel(2*(f-17)+j,f"Fig. {f}   ·   N = {n}, M = {n-1}",
                    "User error bound (m)" if f==17 else "Actuator bound (wavelengths)",
                    lines,x,fit(lines,5))
    return a.close()


def grids(source):
    a = Frame("MA   /   Discrete and continuous positioning",
              "Figs. 19–20    ·    20 dB    ·    1 W    ·    bit/s/Hz",
              "All sets at D = 3 and 4. Larger grids use local moves with nested starts. All choices precede log-rate scoring.",4)
    a.legend([("Grid",GREEN,False),("Continuous coordinate updates",BLUE,False),
              ("Continuous joint refinement",RED,True)])
    for f in (19,20):
        n = 4 if f==19 else 6
        r = read(source,f)
        for j,name in enumerate(("MRT","ZF")):
            lines = [lane(pairs(r,n,name+"_grid"),GREEN),
                     lane(pairs(r,n,name+"_coordinate"),BLUE),lane(pairs(r,n,name+"_joint"),RED,True)]
            ticks = [3,6,9,12,15,18] if f==19 else list(range(3,13))
            a.panel(2*(f-19)+j,f"Fig. {f}   ·   {name}, N = {n}, M = {n-1}",
                    "Sites per axis",lines,ticks,fit(lines,1 if f==19 else 2))
    return a.close()


def validation(root):
    a = Frame("MA   /   Gains on unseen user layouts",
              "50 held-out layouts   ·   1,000 new draws per layout   ·   1 W   ·   Matched instantaneous power policy",
              "Values are paired gains in bit/s/Hz ± two layout standard errors. Labels give antennas × users and linear κ.",4)
    a.legend([("Gain over fixed half-wave array",GREEN,False), ("Gain over fixed two-wave array",BLUE,False)])
    keys = ["p-100-30","p-6-30","m-8-100-7","m-8-6-7","k-4-40","k-4-30"]
    labels = ["6 × 5    κ = 100","6 × 5    κ = 6","8 × 7    κ = 100","8 × 7    κ = 6","4 × 3    κ = 100","4 × 3    κ = 10"]
    info = [json.loads((root/"heldout"/(key+".json")).read_bytes()) for key in keys]
    for i,name in enumerate(("MRT","ZF")):
        for j,(model,label) in enumerate([("folded","Archived projection"),("xy","Cartesian projection")]):
            data = [item[model][name] for item in info]
            groups = [([r[x] for r in data],c) for x,c in [("over_fixed",GREEN),("over_initial",BLUE)]]
            a.interval_panel(2*j+i,name+"   ·   "+label,labels,groups,1.)
    return a.close()


def render(root=HERE,source=None):
    if source is None:
        source = {f"fig{f:02d}":(root/"curves"/f"fig{f:02d}.csv").read_text(encoding="utf8")
                  for f in range(3,21)}
    return dict(convergence=convergence(source),power=main_curves(source,5),
                factor=main_curves(source,7),area=area(source),users=users(source),
                spatial=correlation(source),position=errors(source),grid=grids(source),
                validation=validation(root))


if __name__ == "__main__":
    for name, value in render().items():
        path = HERE/"plots"/(name+".svg")
        require(path.read_bytes() == value.encode(), f"chart mismatch {name}")
        print(name, len(value.encode()))
