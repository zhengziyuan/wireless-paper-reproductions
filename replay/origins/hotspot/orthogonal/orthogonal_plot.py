"""Deterministic figures from physical comparison tables only."""
import csv
import io
import math
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
METHODS = ("legacy","orthogonal","balanced","whitened")
STYLE = {
    "legacy": ("Earlier metric","#9B3F35","7 4"),
    "orthogonal": ("Mean null projector","#006D73",""),
    "balanced": ("Equal-trace projector","#7152A3","8 4"),
    "whitened": ("Noise whitening","#155EB0","4 4"),
}
INK = "#16344C"
SUB = "#425F74"
GRID = "#DBE6ED"


class Page:
    def __init__(self, title, subtitle, height=804):
        uri = "http" + "://www.w3.org/2000/svg"
        self.items = [
           f'<svg xmlns="{uri}" width="1280" height="{height}" viewBox="0 0 1280 {height}">',
           f'<title>{escape(title)}</title><desc>{escape(subtitle)}</desc>',
           f'<rect x="0" y="0" width="1280" height="{height}" fill="#FFFFFF"/>',
           '<g font-family="Segoe UI, Arial, sans-serif">'
        ]
        self.label(36,43,title,28,INK,"start",700)
        self.label(37,73,subtitle,16,SUB)

    def label(self,x,y,text,size=14,fill=INK,align="start",weight=400):
        self.items.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{fill}" '
           f'text-anchor="{align}" font-weight="{weight}">{escape(str(text))}</text>')

    def line(self,x,y,X,Y,color=GRID,width=1,dash=""):
        add = f' stroke-dasharray="{dash}"' if dash else ""
        self.items.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{X:.2f}" y2="{Y:.2f}" '
                          f'stroke="{color}" stroke-width="{width}"{add}/>')

    def marker(self,x,y,name):
        _,ink,_ = STYLE[name]
        if name=="whitened":
            self.items.append(f'<rect x="{x-4:.2f}" y="{y-4:.2f}" width="8" height="8" '
                             f'fill="#FFFFFF" stroke="{ink}" stroke-width="2"/>')
        elif name=="balanced":
            self.items.append(f'<path d="M{x:.2f},{y-5:.2f}l5,9h-10Z" '
                             f'fill="#FFFFFF" stroke="{ink}" stroke-width="2"/>')
        else:
            self.items.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4" fill="#FFFFFF" '
                             f'stroke="{ink}" stroke-width="2"/>')

    def key(self,names):
        x=39
        for name in names:
            title,color,dash = STYLE[name]
            self.line(x,106,x+36,106,color,2.3,dash)
            self.marker(x+18,106,name)
            self.label(x+46,111,title,15,color,"start",600)
            x+=260
        self.line(36,129,1244,129)

    def text(self):
        return "\n".join(self.items+["</g></svg>"])+"\n"


def steps(lo,hi):
    lo,hi = min(0.,lo),max(0.,hi)
    span = max(hi-lo,1e-9)
    raw = span/4.5
    power = 10.**math.floor(math.log10(raw))
    step = min(f*power for f in (1,2,2.5,5,10) if f*power>=raw)
    a = math.floor((lo-.02*span)/step) if lo<0. else 0
    b = math.ceil((hi+.02*span)/step) if hi>0. else 0
    if a==b:b+=1
    return [i*step for i in range(a,b+1)]


def labels(ticks):
    x = max(abs(v) for v in ticks)
    exp = math.floor(math.log10(x)) if x<.01 or x>1e3 else 0
    unit = f"  × 10^{exp}" if exp else ""
    return [format(v/10.**exp,".4g").replace("-","−") for v in ticks],unit


def scale(a,b,x,y):
    return lambda v:x+(y-x)*(v-a)/(b-a)


def score(row,metric):
    if metric in ("maximum","exposure"):
        return 10*math.log10(float(row[metric])),0.
    return float(row[metric]), 2*float(row["paired_se"]) if metric=="mc_delta" else 0.


def panel(page, data, names, metric, title, r, col):
    x0=91+412*col
    top=186+291*r
    x1=x0+310
    bottom=top+196
    series = {key:[score(data[(10*col,u,key)],metric) for u in range(1,7)] for key in names}
    flat = [entry for rows in series.values() for entry in rows]
    ticks = steps(min(y-e for y,e in flat),max(y+e for y,e in flat))
    digits,unit = labels(ticks)
    yy = scale(ticks[0],ticks[-1],bottom,top)
    xx = scale(.8,6.2,x0,x1)
    page.label(x0-54,top-22,f"{title}  ·  {10*col} dB{unit}",17,INK,"start",650)
    for v,txt in zip(ticks,digits,strict=True):
        c = "#7996A7" if v==0 else GRID
        page.line(x0,yy(v),x1,yy(v),c,1.5 if v==0 else 1)
        page.label(x0-11,yy(v)+5,txt,13,SUB,"end")
    page.line(x0,top,x0,bottom,"#A2B7C3")
    for j in range(1,7):
        page.label(xx(j),bottom+21,j,14,SUB,"middle")
    page.label((x0+x1)/2,bottom+43,"Hotspot users",14,SUB,"middle")
    for offset,(key,points) in enumerate(series.items()):
        _,ink,dash = STYLE[key]
        delta = .085*(offset-.5*(len(names)-1))
        for j in range(5):
            page.line(xx(j+1+delta),yy(points[j][0]),xx(j+2+delta),yy(points[j+1][0]),ink,2.2,dash)
        for j,(v,e) in enumerate(points,1):
            x = xx(j+delta)
            if e:
                page.line(x,yy(v-e),x,yy(v+e),ink,1.25)
                for u in (v-e,v+e):page.line(x-3,yy(u),x+3,yy(u),ink,1.25)
            page.marker(x,yy(v),key)

def multi(data,spectral):
    if spectral:
        page = Page("Protected directions in the phase metric",
                    "Columns show the satellite Rician factor. Each panel reports a power ratio in dB. The zero line marks unit weight.")
        fields = [("maximum","Largest eigenvalue"),("exposure","Relative exposure")]
        summary = "Exposure compares the weighting of protected second moments with equal-trace isotropic weighting."
        names = METHODS
    else:
        page = Page("Two-stage gains over the earlier metric",
                    "100 W  ·  Common protection target  ·  Change in bit/s/Hz  ·  Each column uses one satellite Rician factor")
        fields = [("stat_delta","Statistical rate"),("mc_delta","Mean log rate")]
        summary = "Whiskers show two paired standard errors on 1,000 validation channels. Selection uses statistical rate."
        names = METHODS[1:]
    page.key(names)
    for i,(field,title) in enumerate(fields):
        for j in range(3):
            panel(page,data,names,field,title,i,j)
    page.line(36,746,1244,746)
    page.label(37,769,summary,15,SUB)
    page.label(37,790,"Points at the same user count are offset slightly for visibility. Vertical scales are local to each panel.",14,SUB)
    return page.text()


def threshold(data):
    page = Page("The simultaneous +3 dB target",
        "Six hotspots  ·  Ten protected users  ·  20 dB satellite Rician factor  ·  Rate change from the earlier metric (bit/s/Hz)",390)
    for j,method in enumerate(METHODS[1:]):
        page.label(36,164+57*j,STYLE[method][0],16,STYLE[method][1],"start",650)
    for i,(key,title) in enumerate((("stat_delta","Statistical rate"),("mc_delta","Mean log rate"))):
        a=266+518*i
        right=a+399
        series=[score(data[name],key)for name in METHODS[1:]]
        ticks=steps(min(x-s for x,s in series),max(x+s for x,s in series))
        xx=scale(ticks[0],ticks[-1],a,right)
        digits,unit=labels(ticks)
        page.label(a,118,title+unit,18,INK,"start",650)
        for v,t in zip(ticks,digits,strict=True):
            page.line(xx(v),133,xx(v),303,GRID if v else "#7695A6",1 if v else 1.6)
            page.label(xx(v),324,t,13,SUB,"middle")
        for j,(name,(v,w)) in enumerate(zip(METHODS[1:],series,strict=True)):
            y=158+57*j
            ink=STYLE[name][1]
            if w:
                page.line(xx(v-w),y,xx(v+w),y,ink,2.2)
                for p in (v-w,v+w):page.line(xx(p),y-5,xx(p),y+5,ink,1.7)
            else:page.line(xx(0),y,xx(v),y,ink,2.1)
            page.marker(xx(v),y,name)
    page.line(36,344,1244,344)
    page.label(37,371,"Whiskers show two paired standard errors on 1,000 channels. The other 17 settings fail the simultaneous admission test.",15,SUB)
    return page.text()


def draw(files=None):
    text=(HERE/"rates.csv").read_text("utf8") if files is None else files["rates"]
    rows=list(csv.DictReader(io.StringIO(text)))
    data={(int(r["db"]),int(r["U"]),r["metric"]):r for r in rows if r["profile"]=="common"}
    other={r["metric"]:r for r in rows if r["profile"]=="requested"}
    if len(data)!=72 or set(other)!=set(METHODS) or len(rows)!=76:
        raise ValueError("Complete common and original threshold rows are required")
    return dict(gains=multi(data,False),spectrum=multi(data,True),threshold=threshold(other))


if __name__=="__main__":
    for tag,xml in draw().items():
        if (HERE/f"{tag}.svg").read_bytes()!=xml.encode():
            raise ValueError("Replay changed "+tag)
        print(tag,"verified")
