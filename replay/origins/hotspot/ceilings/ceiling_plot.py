"""Draw the two supplemental figures from the released tables only."""
import csv
import io
import math
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
INK = "#172D43"
FAINT = "#496173"
GRID = "#D8E2E8"
BLUE = "#2465AD"
TEAL = "#008274"
RED = "#B5442D"
GOLD = "#A56708"


def read(text):
    rows = []
    for row in csv.DictReader(io.StringIO(text)):
        rows.append({k:float(v) if v and k not in ("panel","kind","method","cap") else v
                     for k,v in row.items()})
    return rows


class Svg:
    def __init__(self,width,height,title,sub):
        self.width = width
        self.height = height
        uri = "http"+"://www.w3.org/2000/svg"
        self.s = [f'<svg xmlns="{uri}" width="{width}" height="{height}" '
                  f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title sub">',
                  '<title id="title">'+escape(title)+'</title>',
                  '<desc id="sub">'+escape(sub)+'</desc>',
                  '<g font-family="Arial, Helvetica, sans-serif">']
        self.rect(0,0,width,height,"#FFFFFF")
        self.label(43,49,title,29,bold=True)
        self.label(44,80,sub,17,FAINT)

    def image(self):
        return "\n".join(self.s+['</g>','</svg>',''])

    def rect(self,x,y,w,h,color):
        self.s.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')

    def label(self,x,y,t,size=16,color=INK,anchor="start",bold=False):
        self.s.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" '
                      f'text-anchor="{anchor}" font-weight="{700 if bold else 400}">{escape(str(t))}</text>')

    def path(self,points,color,width=2,dash=False):
        p = " ".join(f"{a:.2f},{b:.2f}" for a,b in points)
        d = 'stroke-dasharray="7 5"' if dash else ""
        self.s.append(f'<polyline fill="none" points="{p}" stroke="{color}" '
                      f'stroke-width="{width}" stroke-linejoin="round" {d}/>')

    def dot(self,x,y,color,ring=False):
        radius,inside = (6.2,"#FFFFFF") if ring else (3.3,color)
        self.s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" fill="{inside}" '
                      f'stroke="{color}" stroke-width="1.4"/>')

    def series(self,xx,yy,color,dash=False):
        self.path(zip(xx,yy),color,1.9 if dash else 2.6,dash)
        for x,y in zip(xx,yy):
            self.dot(x,y,color,dash)


def nice_step(top):
    power = 10**math.floor(math.log10(top/5.))
    return next(power*s for s in (1.,1.5,2.,2.5,3.,4.,5.,6.,8.,10.) if power*s>=top/5.)


def axes(doc,a,b,w,h,title,x,maximum,xlabel,unit="bit/s/Hz"):
    """Zero-based vertical scale. x encodes the actual numeric spacing."""
    step = nice_step(maximum*1.02)
    ticks = math.ceil(maximum*1.02/step)
    upper = ticks*step
    doc.label(a,b-25,title,19,bold=True)
    doc.label(a+w,b-25,unit,16,FAINT,"end")
    for j in range(ticks+1):
        y = b+h*(1.-j/ticks)
        doc.path([(a,y),(a+w,y)],GRID if j else FAINT,1)
        doc.label(a-12,y+5,f"{j*step:g}",15,FAINT,"end")
    xx = [a+9.+(v-min(x))/(max(x)-min(x))*(w-18.) for v in x]
    for x0,t in zip(xx,x):
        doc.path([(x0,b+h),(x0,b+h+4)],FAINT,1)
        doc.label(x0,b+h+23,f"{t:g}",15,FAINT,"middle")
    doc.label(a+w/2,b+h+47,xlabel,16,FAINT,"middle")
    return xx, lambda t:b+h*(1.-t/upper)


def overview(data):
    doc = Svg(1340,1226,"Instantaneous hotspot sum rate and independent ceilings",
        "100 W transmit power   /   3 dB protection   /   25 cells   /   means over 1,000 paired channels per setting")
    cur = [("Direct","direct_upper",BLUE),("Random","random_upper",TEAL),("Joint","any_upper",RED)]
    for x,label,c in [(45,"Direct",BLUE),(199,"Random",TEAL),(377,"Joint",RED)]:
        doc.path([(x,116),(x+35,116)],c,2.6)
        doc.label(x+46,122,label,17,c,bold=True)
    for x,label,ring in [(570,"Returned rate",False),(825,"Compatible ceiling",True)]:
        doc.path([(x,116),(x+52,116)],INK,2,ring)
        doc.dot(x+26,116,INK,ring)
        doc.label(x+64,122,label,17)
    for j,(panel,title,xkey,xlabel) in enumerate([
        ("4a","4a   /   Satellite K = 10 dB","U","Hotspot users"),
        ("4b","4b   /   Satellite K = 20 dB","U","Hotspot users"),
        ("8a","8a   /   Six hotspot users","factor_dB","Satellite K (dB)"),
        ("8b","8b   /   One hotspot user","factor_dB","Satellite K (dB)"),
        ("9","9   /   Six users, K = 12 dB","elements","Elements per cell (thousands)")]):
        rows = [r for r in data if r["panel"]==panel]
        if panel=="9":
            rows.append(next(r for r in data if r["case"]==16))
        x = [r[xkey]/(1000 if panel=="9" else 1) for r in rows]
        top = max(r[k] for r in rows for _,k,_ in cur)
        xx,f = axes(doc,88+646*(j%2),203+339*(j//2),555,220,title,x,top,xlabel)
        for dashed in [True,False]:
            for name,limit,c in cur:
                key = limit if dashed else name
                doc.series(xx,[f(r[key]) for r in rows],c,dashed)
    doc.rect(708,845,591,309,"#F3F7F8")
    doc.label(732,883,"How to read the ceilings",21,bold=True)
    for j,(c,name,scope) in enumerate([
            (BLUE,"Direct","No surface path"),
            (TEAL,"Random","The same draw’s fixed phase vector"),
            (RED,"Joint","Any shared unit-modulus phase vector")]):
        y = 925+j*35
        doc.label(732,y,name,17,c,bold=True)
        doc.label(838,y,scope,17)
    for j,line in enumerate([
            "A filled dot inside a ring denotes overlap at this scale.",
            "The upper tests relax some multiuser interference.",
            "The vertical difference can overstate realizable gains.",
            "Panel 9 shares its last setting with 8a at K = 12 dB."]):
        doc.label(732,1040+28*j,line,16,FAINT)
    doc.label(44,1196,"Sources   /   means.csv   ·   35 distinct settings   ·   Lines connect simulated values only.",15,FAINT)
    return doc.image()


def single(means,brackets,methods):
    doc = Svg(1340,1024,"One hotspot with fifteen protected receivers",
        "100 W   /   1,000 paired channels per K   /   arbitrary shared surface phase   /   rates and differences in bit/s/Hz")
    data = sorted((r for r in means if r["U"]==1),key=lambda r:r["factor_dB"])
    fixed = {(r["case"],r["kind"]):r for r in brackets}
    curve = {r["case"]:r for r in methods if r["method"]=="Joint"}
    xx = [r["factor_dB"] for r in data]
    any_phase = [fixed[r["case"],"any"] for r in data]
    joint = [curve[r["case"]] for r in data]
    for j,(title,level) in enumerate([("A   /   Mean difference","width"),("B   /   95th percentile","q95")]):
        y0 = [r["gap" if j==0 else "q95"] for r in joint]
        y1 = [r[level] for r in any_phase]
        x,f = axes(doc,90+647*j,193,555,227,title,xx,max(y0+y1),"Satellite K (dB)")
        doc.series(x,[f(y) for y in y1],BLUE,True)
        doc.series(x,[f(y) for y in y0],RED)
    for x,label,c,ring in [(48,"Ceiling minus returned Joint rate",RED,False),
                            (590,"Ceiling minus independent feasible rate",BLUE,True)]:
        doc.path([(x,119),(x+51,119)],c,2,ring)
        doc.dot(x+26,119,c,ring)
        doc.label(x+64,125,label,17)
    doc.label(50,516,"C   /   Mean rates and the widest single-channel intervals",20,bold=True)
    columns = [(51,"Panel"),(221,"K (dB)"),(351,"Joint"),(483,"Feasible"),(610,"Ceiling"),
               (752,"Mean gap"),(932,"Max width"),(1106,"Direct max*"),(1273,"Random max*")]
    doc.rect(43,535,1254,38,INK)
    for j,(x,label) in enumerate(columns):
        doc.label(x,560,label,16,"#FFFFFF","start" if j==0 else "end",True)
    for i,(r,w,z) in enumerate(zip(data,any_phase,joint)):
        k = r["case"]
        values = [r["panel"],f"{r['factor_dB']:g}",f"{r['Joint']:.4f}",f"{w['lower']:.4f}",
                  f"{w['upper']:.4f}",f"{z['gap']:.5f}",f"{w['maximum']:.5f}",
                  f"{fixed[k,'direct']['maximum']:.2e}",f"{fixed[k,'random']['maximum']:.2e}"]
        y = 573+i*30
        if i%2==0:
            doc.rect(43,y,1254,30,"#EEF4F7")
        for j,((x,_),s) in enumerate(zip(columns,values)):
            color = RED if j in (2,5) else BLUE if j in (3,6) else INK
            doc.label(x,y+21,s,16,color,"start" if j==0 else "end")
    for i,s in enumerate([
        "Mean gap uses Joint. Max width measures the largest difference between a verified ceiling and the independent feasible rate.",
        "* Direct and Random use the same fixed channel for each pair of lower and upper tests. Their columns give maximum widths.",
        "The feasible proposal can fall below Joint. These differences can exceed the true optimization error.",
        "Sources   /   means.csv   ·   methods.csv   ·   single.csv   ·   Connecting lines only indicate the sampled trend."]):
        doc.label(48,906+30*i,s,16,FAINT)
    return doc.image()


def sensitivity(methods):
    from ceiling_report import replace_tests
    rows = replace_tests(methods)
    doc = Svg(1450,620,"Sensitivity of the mean ranking to unfinished solves",
        "Keep every stopped return fixed. For the remaining draws allow any feasible rate in each method’s own channel class.")
    marks = [("A","#105D75","First method higher"),("B","#8B4226","Second method higher"),
             ("?","#E7EDF0","Ordering unresolved")]
    for n,(symbol,color,label) in enumerate(marks):
        x = 45+371*n
        doc.rect(x,106,28,28,color)
        doc.label(x+14,126,symbol,16,INK if symbol=="?" else "#FFFFFF","middle",True)
        doc.label(x+40,127,label,17)
    offset = 291
    for panel,start,end in [("4a",0,6),("4b",6,12),("8a",12,21),("8b",21,29),("9",29,35)]:
        a,b = offset+31*start,offset+31*end-2
        doc.label((a+b)/2,172,"Panel "+panel,17,INK,"middle",True)
        doc.path([(a,182),(b,182)],FAINT,1)
    doc.label(45,206,"A  /  B",17,INK,bold=True)
    for i in range(35):
        doc.label(offset+31*i+14.5,206,f"{i:02d}",14,FAINT,"middle")
    for j,r in enumerate(rows):
        y = 219+65*j
        doc.label(45,y+22,r["first"]+"  /  "+r["second"],18,bold=True)
        doc.label(45,y+44,f"{len(r['first_above'])} A     {len(r['second_above'])} B"
                             f"     {len(r['unresolved'])} unresolved",15,FAINT)
        for i in range(35):
            item = 0 if i in r["first_above"] else 1 if i in r["second_above"] else 2
            key,color,_ = marks[item]
            x = offset+31*i
            doc.rect(x,y,29,50,color)
            doc.label(x+14.5,y+31,key,17,INK if key=="?" else "#FFFFFF","middle",True)
    for j,label in enumerate([
            "A letter means the lower mean for that method exceeds the other method’s upper mean by more than 0.0000002 bit/s/Hz.",
            "The possible rates range from zero to the matching per-draw ceiling for blocked or limited solves. AO20 has no separate stop mask.",
            "An unresolved comparison can reflect a loose upper bound. It does not imply that a reversal is attainable.",
            "Source   /   methods.csv   ·   Columns give the 35 case IDs   ·   Deterministic sensitivity analysis on the saved channels."]):
        doc.label(44,506+29*j,label,16,FAINT)
    return doc.image()


def draw(tables):
    means = read(tables["means"])
    return dict(overview=overview(means),
                single=single(means,read(tables["single"]),read(tables["methods"])),
                sensitivity=sensitivity(read(tables["methods"])))


if __name__=="__main__":
    tables = {k:(HERE/(k+".csv")).read_text(encoding="utf-8")
              for k in ("means","methods","single")}
    for file,svg in draw(tables).items():
        if svg.encode()!=(HERE/(file+".svg")).read_bytes():
            raise ValueError(file+" does not replay")
        print(file+".svg matches")

