"""Render the MA grid and ordering comparisons from the CSV tables."""
from pathlib import Path
from html import escape
import csv
import io
import math

HERE = Path(__file__).resolve().parent
NAVY = "#182F46"
SHADE = "#E4F0F8"
LIGHT = "#D5E0E8"
GREY = "#4A6273"
PRIMARY = "#095FA3"
LOCAL = "#B54A2D"
HISTORICAL = "#63717C"
REFINED = "#00806E"


def parse(text):
    rows = []
    for r in csv.DictReader(io.StringIO(text)):
        rows.append({k:float(v) if v and k not in ("mode","method") else v
                     for k,v in r.items()})
    return rows


def coordinates(points):
    return " ".join(f"{x:.2f},{y:.2f}" for x,y in points)


class Page:
    width = 1370
    def __init__(self,height,title,description):
        uri = "http"+"://www.w3.org/2000/svg"
        self.svg = [
            f'<svg xmlns="{uri}" width="{self.width}" height="{height}" '
            f'viewBox="0 0 {self.width} {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title>',
            f'<desc id="desc">{escape(description)}</desc>',
            '<g font-family="Arial, Helvetica, sans-serif">']
        self.box(0,0,self.width,height,"#FFFFFF")
        self.label(42,49,title,size=29,bold=True)
        self.label(43,82,description,size=17,color=GREY)

    def label(self,x,y,t,size=16,color=NAVY,anchor="start",bold=False):
        self.svg.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" '
                        f'font-size="{size}" text-anchor="{anchor}" '
                        f'font-weight="{700 if bold else 400}">{escape(str(t))}</text>')

    def box(self,x,y,w,h,fill):
        self.svg.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{fill}"/>')

    def path(self,points,color,w=2.,dash=None):
        patt = f' stroke-dasharray="{dash}"' if dash else ""
        self.svg.append(f'<polyline points="{coordinates(points)}" fill="none" stroke="{color}" '
                        f'stroke-width="{w}" stroke-linejoin="round"{patt}/>')

    def shade(self,points,color):
        self.svg.append(f'<polygon points="{coordinates(points)}" fill="{color}"/>')

    def mark(self,x,y,color,style):
        if style=="square":
            self.box(x-4,y-4,8,8,color)
        if style=="dot":
            self.svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.2" '
                            f'stroke="#FFFFFF" stroke-width="1.1" fill="{color}"/>')

    def image(self):
        return "\n".join(self.svg+["</g>","</svg>",""])


def ticks(lo,hi):
    span = max(1.e-6,hi-lo)
    exponent = 10.**math.floor(math.log10(span/5.))
    step = min(v*exponent for v in (1.,1.5,2.,2.5,3.,4.,5.,6.,8.,10.) if v*exponent>=span/5.)
    a = math.floor(lo/step)
    b = math.ceil(hi/step)
    return [j*step for j in range(a,b+1)]


def axis(page,left,top,width,height,title,marks):
    def level(t):
        return top+height*(marks[-1]-t)/(marks[-1]-marks[0])
    page.label(left,top-25,title,19,bold=True)
    page.label(left+width,top-25,"bit/s/Hz",16,GREY,"end")
    for t in marks:
        y = level(t)
        page.path([(left,y),(left+width,y)],GREY if t==0 else LIGHT,1.)
        page.label(left-12,y+5,f"{t:g}",15,GREY,"end")
    return level


STYLES = [
    ("","Full grid",PRIMARY,"dot",None,2.8),
    ("sorted_prior_","Earlier search, sorted",LOCAL,"square","6 4",2.0),
    ("source_","Source continuous",HISTORICAL,None,"4 5",2.1),
    ("refined_","Refined continuous",REFINED,None,"12 5 2 5",2.1),
]


def grid_plot(rows):
    figure = int(rows[0]["figure"])
    n = int(rows[0]["n"])
    page = Page(987,f"Figure {figure}   /   Full grid search with {n} movable antennas",
                f"{n-1} users   ·   1 W   ·   Rician K = 100   ·   50 layouts   ·   minimum separation 0.5 wavelengths")
    for x,entry in zip([45,245,526,805],STYLES):
        _,label,color,style,dash,w = entry
        page.path([(x,123),(x+49,123)],color,w,dash)
        page.mark(x+25,123,color,style)
        page.label(x+59,128,label,16)
    page.box(1080,114,34,17,SHADE)
    page.label(1125,128,"Full grid ±1 SE",16)
    for r,mode in enumerate(("MRT","ZF")):
        data = [v for v in rows if v["mode"]==mode]
        levels = []
        for metric in ("original","fresh"):
            for p in data:
                levels.extend(p[k+metric] for k,*_ in STYLES)
                levels.extend([p[metric]+s*p[metric+"_se"] for s in (-1,1)])
        add = .07*(max(levels)-min(levels))
        marks = ticks(min(levels)-add,max(levels)+add)
        width,height = 552,221
        for j,(metric,label) in enumerate([("original","10 original draws"),("fresh","1,000 fresh draws")]):
            left,top = 94+648*j,208+340*r
            y = axis(page,left,top,width,height,mode+"   /   "+label,marks)
            xs = [left+6+(width-12)*v/(len(data)-1) for v in range(len(data))]
            for xx,item in zip(xs,data):
                page.label(xx,top+height+24,int(item["D"]),14,GREY,"middle")
                page.path([(xx,top+height),(xx,top+height+5)],GREY,1.)
            page.label(left+width/2,top+height+51,"Grid points per axis, D",16,GREY,"middle")
            band = []
            for s in (1,-1):
                edge = [(x,y(p[metric]+s*p[metric+"_se"])) for x,p in zip(xs,data)]
                band.extend(edge if s>0 else edge[::-1])
            page.shade(band,SHADE)
            for prefix,_,color,style,dash,w in reversed(STYLES):
                points = [(x,y(p[prefix+metric])) for x,p in zip(xs,data)]
                page.path(points,color,w,dash)
                for x0,y0 in points:
                    page.mark(x0,y0,color,style)
    page.box(43,855,1281,2,LIGHT)
    for i,t in enumerate([
        "Every placement is selected on the statistical objective. The vertical axis shows achieved mean sum rate on the specified draws.",
        "Each grid set is deployed in increasing site order. The earlier search was exhaustive at D = 3 and 4, then local at larger D.",
        "The band uses one standard error across 50 layout means. Both continuous designs are fixed across resolutions.",
        f"Source   /   fig{figure}.csv   ·   Matching scales within each receiver row. Lines connect tested integer resolutions."]):
        page.label(44,884+27*i,t,16,GREY)
    return page.image()


def ordering(data):
    page = Page(913,"Antenna order and selection on ten draws",
        "3 × 3 grid   ·   mean change relative to the statistical set in increasing site order   ·   all 50 paired layouts")
    for x,color,t in [(48,LOCAL,"Ten draws used to choose the alternative"),
                      (561,PRIMARY,"1,000 new draws")]:
        page.box(x,111,22,19,color)
        page.label(x+35,126,t,17)
    page.path([(950,108),(950,132)],NAVY,2.)
    for y in (108,132):
        page.path([(944,y),(956,y)],NAVY,2.)
    page.label(972,126,"±1 paired standard error",17)
    width,height = 550,185
    for i,n in enumerate((4,6)):
        for j,mode in enumerate(("MRT","ZF")):
            rows = [r for k in ("permuted","oracle") for r in data
                    if r["n"]==n and r["mode"]==mode and r["method"]==k]
            left,top = 104+j*644,208+307*i
            points = [0.]
            for z in rows:
                for metric in ("original","fresh"):
                    for k in (-1.,1.):
                        points.append(z[metric+"_effect"]+k*z[metric+"_paired_se"])
            lo,hi = min(points),max(points)
            marks = ticks(lo-.12*(hi-lo),hi+.16*(hi-lo))
            y = axis(page,left,top,width,height,f"{n} antennas   /   {mode}",marks)
            for k,row in enumerate(rows):
                center = left+width*(.25+.5*k)
                for a,(metric,color) in enumerate([("original",LOCAL),("fresh",PRIMARY)]):
                    x = center+(a-.5)*98
                    change,se = row[metric+"_effect"],row[metric+"_paired_se"]
                    bar = y(change)
                    zero = y(0.)
                    page.box(x-30,min(bar,zero),60,abs(bar-zero),color)
                    low,high = y(change-se),y(change+se)
                    page.path([(x,low),(x,high)],NAVY,1.8)
                    for v in (low,high):
                        page.path([(x-8,v),(x+8,v)],NAVY,1.8)
                    label_y = low+17 if change+se<0 else high-7
                    page.label(x,label_y,f"{change:+.3f}",15,color,"middle",True)
                label = "Reorder the set" if k==0 else "Select any ordered array"
                page.label(center,top+height+26,label,16,GREY,"middle")
    page.box(42,763,1282,2,LIGHT)
    for j,t in enumerate([
        "Reorder the set keeps the statistically selected sites and tests all antenna labels on those sites.",
        "Select any ordered array also changes the sites. The ten-draw search compares 3,024 arrays for N = 4 and 60,480 for N = 6.",
        "The same alternative is evaluated on fresh scattering without further selection. Whiskers use paired layout differences.",
        "Source   /   ordering.csv   ·   Vertical scales differ by panel. Values are changes in achieved sum rate."]):
        page.label(44,796+29*j,t,16,GREY)
    return page.image()


def draw(files):
    charts = {key:grid_plot(parse(files[key])) for key in ("fig19","fig20")}
    charts["ordering"] = ordering(parse(files["ordering"]))
    return charts


if __name__=="__main__":
    tables = {name:(HERE/(name+".csv")).read_text(encoding="utf-8")
              for name in ("fig19","fig20","ordering")}
    for name,content in draw(tables).items():
        if (HERE/(name+".svg")).read_bytes()!=content.encode():
            raise ValueError("replay "+name)
        print(name+".svg matches")
