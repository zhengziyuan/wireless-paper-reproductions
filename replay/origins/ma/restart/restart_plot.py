"""Standalone SVGs made from the paired CSV exports."""
import csv
from html import escape
import io
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
INK = "#172F46"
TEXT = "#496273"
LINE = "#D0DFE9"
PANEL = "#F1F6FA"
WHITE = "#FFFFFF"
SEA = "#007363"
BLUE = "#095E9D"
FIRE = "#B54827"
SOFT = "#687883"


def rows(source):
    return list(csv.DictReader(io.StringIO(source)))


def fmt(x,d=3):
    return "0" if x==0. else (f"{x:+.{d}f}" if abs(x)>=.5*10**(-d) else f"{x:+.1e}")


def ticks(lo,hi,target):
    span = max(hi-lo,1.e-8)
    raw = span/target
    unit = 10.**math.floor(math.log10(raw))
    step = next(k*unit for k in (1.,1.5,2.,2.5,3.,4.,5.,6.,8.,10.) if k*unit>=raw)
    return [i*step for i in range(math.floor(lo/step),math.ceil(hi/step)+1)]


def project(values,origin,end):
    return lambda value:origin+(end-origin)*(value-values[0])/(values[-1]-values[0])


class Figure:
    width = 1480
    def __init__(self,height,title,caption):
        uri = "http"+"://www.w3.org/2000/svg"
        self.body = [f'<svg xmlns="{uri}" width="{self.width}" height="{height}" '
                     f'viewBox="0 0 {self.width} {height}" role="img" aria-labelledby="head sub">',
                     f'<title id="head">{escape(title)}</title>',
                     f'<desc id="sub">{escape(caption)}</desc>',
                     '<g font-family="Arial,Helvetica,sans-serif">']
        self.rect(0,0,self.width,height,WHITE)
        self.text(43,54,title,size=31,bold=True)
        self.text(44,88,caption,size=18,color=TEXT)

    def text(self,x,y,t,size=16,color=INK,anchor="start",bold=False):
        self.body.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" '
                         f'text-anchor="{anchor}" font-weight="{700 if bold else 400}">'
                         f'{escape(str(t))}</text>')

    def rect(self,x,y,w,h,color):
        self.body.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" '
                         f'height="{h:.2f}" fill="{color}"/>')

    def line(self,x1,y1,x2,y2,color=LINE,width=1):
        self.body.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" '
                         f'y2="{y2:.2f}" stroke="{color}" stroke-width="{width}"/>')

    def circle(self,x,y,color,r=5):
        self.body.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}" '
                         f'stroke="{WHITE}" stroke-width="1.2"/>')

    def interval(self,scale,y,x,se,color):
        self.line(scale(x-se),y,scale(x+se),y,color,2.1)
        for k in (x-se,x+se):
            self.line(scale(k),y-4,scale(k),y+4,color,1.8)
        self.circle(scale(x),y,color,5.3)

    def legend(self,items):
        for x,color,label in items:
            self.circle(x,131,color,6.3)
            self.text(x+16,137,label,17)

    def finish(self,y,lines):
        self.line(43,y,self.width-43,y,LINE,2)
        for j,t in enumerate(lines):
            self.text(44,y+31+28*j,t,16,TEXT)
        return "\n".join([*self.body,"</g>","</svg>",""])


POLICIES = (("base","Two lattices",SOFT),("blind","Blind +4",BLUE),
            ("screen1","Pool +1",BLUE),("screen4","Pool +4",BLUE),
            ("coarse1","Coarse +1",BLUE),("coarse4","Coarse +4",BLUE),
            ("mixed","Pool + coarse +8",SEA),("dense","Dense grid",FIRE),
            ("polished","Dense +1",FIRE))


def comparison(csv_data):
    chart = Figure(1120,"Continuous restarts against the finest grid",
        "Achieved sum-rate difference in bit/s/Hz   ·   50 layouts with 1,000 fresh draws each   ·   points show means with ±1 paired standard error")
    chart.legend([(50,SOFT,"Two-start baseline"),(349,BLUE,"One seed family"),
                  (635,SEA,"Both seed families"),(921,FIRE,"Dense grid required")])
    data = rows(csv_data)
    for line,n in enumerate((4,6)):
        for col,mode in enumerate(("MRT","ZF")):
            part = {q["method"]:(float(q["fresh"]),float(q["fresh_se"])) for q in data
                    if q["n"]==str(n) and q["mode"]==mode and
                    q["order"]=="raw" and q["against"]=="dense"}
            part["dense"] = (0.,0.)
            origin = 45+725*col
            a,b = origin+166,origin+556
            y0 = 222+396*line
            chart.text(origin,y0-34,f"{n} antennas   /   {mode}",21,bold=True)
            chart.text(origin+653,y0-34,"Dense D = "+("18" if n==4 else "12"),
                       16,TEXT,"end")
            bounds = [x+s*e for x,e in part.values() for s in (-1,1)]
            pad = .065*(max(bounds)-min(bounds))
            axis = ticks(min(bounds)-pad,max(bounds)+pad,5.)
            scale = project(axis,a,b)
            chart.rect(origin-4,y0+6*32-14,664,28,PANEL)
            for t in axis:
                x = scale(t)
                chart.line(x,y0-14,x,y0+271,SOFT if t==0. else LINE,1.6 if t==0. else 1.)
                chart.text(x,y0+298,f"{t:g}",15,TEXT,"middle")
            for index,(k,label,color) in enumerate(POLICIES):
                y = y0+32*index
                avg,se = part[k]
                chart.text(origin,y+5,label,16,color,bold=k=="mixed")
                chart.interval(scale,y,avg,se,color)
                chart.text(origin+653,y+5,fmt(avg,4),16,color,"end",k=="mixed")
    return chart.finish(959,[
        "Right of zero is above the dense grid. Each panel uses its own scale. Layouts share scattering draws and retain solver label order.",
        "Blind takes four unscreened arrays. Pool screens 256 feasible arrays. Coarse searches a 4 × 4 grid and avoids symmetry duplicates.",
        "The + count is the number of additional solves after the two lattices. Dense +1 runs only one solve from the finest-grid winner.",
        "The finest grid is a discrete statistical benchmark. Each curve is evaluated on fast channels after fixing the locations.",
        "Source   /   gains.csv   ·   order = raw   ·   against = dense"])


def ranking(csv_data):
    chart = Figure(869,"How well does the statistical score rank the arrays?",
        "Two lattices, four screened arrays and four coarse-grid starts   ·   45 pairs per layout   ·   50 layouts per panel")
    data = [q for q in rows(csv_data) if q["order"]=="raw"]
    left = (("original",SOFT,"Original 10"),("fresh",BLUE,"Fresh 1,000"),("clear",SEA,"Clear fresh pairs"))
    right = (("fit_gain",FIRE,"Same 500 draws"),("test_gain",BLUE,"Other 500 draws"))
    chart.text(44,144,"Pairwise agreement",22,bold=True)
    chart.text(804,144,"Empirical choice minus statistical choice",22,bold=True)
    for x,(_,color,label) in zip((51,244,444),left,strict=True):
        chart.circle(x,181,color,6)
        chart.text(x+16,187,label,17)
    for x,(_,color,label) in zip((812,1086),right,strict=True):
        chart.circle(x,181,color,6)
        chart.text(x+16,187,label,17)
    for col,series in enumerate((left,right)):
        base = (44,804)[col]
        a,b = base+116,base+535
        bounds = [] if not col else [0.]
        for row in data:
            for metric,_,_ in series:
                value = float(row[metric if col else metric+"_fraction"])
                e = float(row[metric+"_se"])
                bounds.extend((value-e,value+e))
        if not col:
            low = max(0.,min(bounds)-.01)
            step = next(v for v in (.005,.01,.02,.025,.05,.1,.2) if v>=(1.-low)/6.)
            count = math.ceil((1.-low)/step)
            marks = [1.-i*step for i in range(count,-1,-1)]
        else:
            pad = .04*(max(bounds)-min(bounds))
            marks = ticks(min(bounds)-pad,max(bounds)+pad,6.)
        scale = project(marks,a,b)
        for j in (0,2):
            chart.rect(base-4,213+100*j,640,96,PANEL)
        for t in marks:
            x = scale(t)
            chart.line(x,213,x,609,TEXT if t==0. else LINE)
            chart.text(x,635,(f"{t:g}" if col else f"{100*t:g}"),15,TEXT,"middle")
        for j,row in enumerate(data):
            y = 261+100*j
            label = row["n"]+"   /   "+row["mode"]
            chart.text(base,y+5,label,16,bold=True)
            for k,(metric,color,_) in enumerate(series):
                value = float(row[metric if col else metric+"_fraction"])
                e = float(row[metric+"_se"])
                y1 = y+25*(k-(len(series)-1)/2)
                chart.interval(scale,y1,value,e,color)
                chart.text(base+628,y1+5,fmt(value,4) if col else f"{100*value:.1f}%",
                           16,color,"end")
        title = "Difference in rate  (bit/s/Hz)" if col else "Agreement  (%)"
        chart.text((a+b)/2,667,title,16,TEXT,"middle")
    return chart.finish(699,[
        "Left   /   Exclude statistical ties within 1e-8. Clear pairs have a fresh-rate gap exceeding both 1e-8 and two paired sampling errors.",
        "Right   /   Select the best empirical mean on 500 draws and evaluate it on the same and the other half. Swap halves and average.",
        "Only the diagnostic sees the selection half. All ten arrays and the statistical choice are fixed before any fast-channel evaluation.",
        "Points show means or pooled fractions. Whiskers give one standard error with layouts as clusters.",
        "Source   /   ranking.csv   ·   order = raw   ·   rows identify antenna count and beam rule"])


def scatter(csv_data):
    chart = Figure(1065,"Does the placement advantage carry through to the fast channel?",
        "Both seed families minus the finest grid   ·   one point per layout   ·   1,000 fresh draws per layout   ·   raw antenna order")
    chart.legend([(53,SEA,"Same sign"),(322,FIRE,"Opposite signs"),(617,SOFT,"Near tie"),
                  (896,BLUE,"Mean over layouts")])
    data = rows(csv_data)
    for line,n in enumerate((4,6)):
        for col,mode in enumerate(("MRT","ZF")):
            part = [q for q in data if q["n"]==str(n) and q["mode"]==mode]
            pairs = [(float(q["mixed_stat"])-float(q["dense_stat"]),
                      float(q["mixed_raw_fresh"])-float(q["dense_raw_fresh"])) for q in part]
            a,b = 110+722*col,680+722*col
            y0,y1 = 206+362*line,436+362*line
            chart.text(a-52,y0-23,f"{n} antennas   /   {mode}",20,bold=True)
            chart.text(b,y0-23,"Vertical   /   achieved rate difference",16,TEXT,"end")
            def limits(values):
                span = max(values)-min(values)
                return ticks(min(0.,min(values)-.04*span),max(0.,max(values)+.04*span),6.)
            mx = limits([p[0] for p in pairs])
            my = limits([p[1] for p in pairs])
            fx,fy = project(mx,a,b),project(my,y1,y0)
            for t in mx:
                chart.line(fx(t),y0,fx(t),y1,TEXT if t==0 else LINE)
                chart.text(fx(t),y1+23,f"{t:g}",15,TEXT,"middle")
            for t in my:
                chart.line(a,fy(t),b,fy(t),TEXT if t==0 else LINE)
                chart.text(a-16,fy(t)+5,f"{t:g}",15,TEXT,"end")
            chart.text((a+b)/2,y1+52,"Statistical score difference  (bit/s/Hz)",16,TEXT,"middle")
            for x,y in pairs:
                color = SOFT if min(abs(x),abs(y))<=1.e-8 else (SEA if x*y>0. else FIRE)
                chart.circle(fx(x),fy(y),color,4.5)
            xm = fx(sum(x for x,_ in pairs)/len(pairs))
            ym = fy(sum(y for _,y in pairs)/len(pairs))
            chart.rect(xm-7,ym-7,14,14,WHITE)
            chart.rect(xm-5,ym-5,10,10,BLUE)
    return chart.finish(895,[
        "A point above zero achieved a higher mean rate on the shared draws. A point right of zero received a higher statistical score.",
        "The two quantities share units but evaluate different models. Axes are scaled separately for each panel.",
        "The continuous design keeps the best statistical score from two lattice, four screened and four coarse-grid starts.",
        "The discrete comparator uses the complete D = 18 grid for four antennas and D = 12 grid for six antennas.",
        "Source   /   layouts.csv   ·   both axes in bit/s/Hz   ·   near ties within 1e-8 of either axis"])


def draw(tables):
    return dict(restart=comparison(tables["gains"]),ranking=ranking(tables["ranking"]),
                transfer=scatter(tables["layouts"]))


if __name__=="__main__":
    inputs = {name:(HERE/(name+".csv")).read_text(encoding="utf-8")
              for name in ("gains","ranking","layouts")}
    for name,content in draw(inputs).items():
        if content.encode()!=(HERE/(name+".svg")).read_bytes():
            raise ValueError(name+" SVG comparison")
        print(name,"verified")
