"""Numeric ordinate reader for a locally supplied copy of the final JSAC paper.

A release may contain numbers from the plot, but no page, path or Form stream.
The optional PDF reader expects the edition with the documented stream digests.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
from bisect import bisect_left

HERE = Path(__file__).resolve().parent
SCHEMES = ('AP-NoRIS','MR-S-NoRIS','MR-TTS-NoRIS','AP-AO','MR-S-PA','MR-TTS-PA','MR-S-TS','MR-TTS-TS')
COLORS = ('0.376 0.447 0.455 RG','0.701 G','0.439 0.384 0.2 RG','0.443 0.114 0.69 RG',
          '0.761 0.071 0.573 RG','1 0.655 0.196 RG','0.373 0.741 1 RG','0.937 0.251 0.251 RG')
GROUPS = ('M_AP','M_MR_TTS_TS','S_AP','S_MR_TTS_TS','S_AP','S_MR_TTS_TS')
PALETTE = (COLORS[4],COLORS[7],COLORS[0],COLORS[2],'0.208 0.349 0.878 RG',COLORS[6])
LABELS_11 = tuple(f'{name}_kL{db}'+('' if i<2 else '_offset1.25' if i<4 else '_offset2.5')
                  for i,name in enumerate(GROUPS) for db in (20,0))
LABELS_12 = tuple(f'{t},{db}dB' for t in ('M-AP','M-MR','S-AP','S-MR') for db in (20,0))
LIMITS = {2:(0,7.5),3:(0,3.5),4:(0,14),5:(0,4.5),6:(2,11),7:(1,5),
          8:(1,4),9:(2,6.5),10:(2.5,7.5),11:(0,14),12:(0,24)}
POLY = re.compile(r'q 1 0 0 1 ([\d.-]+) ([\d.-]+) cm\s*0 0 m\s*((?:[\d.-]+ [\d.-]+ l\s*)+)S\s*Q')
STROKE = re.compile(r'(?:[\d.]+ [\d.]+ )?[\d.]+ (?:RG|G)\b')
DASH = re.compile(r'\[([^]]*)\]0 d\b')


def require(ok,why):
    if not ok:
        raise ValueError(why)


def ticks(k):
    if k in (2,3):
        return [2**(i/2) for i in range(11 if k==2 else 13)]
    if k in (4,5,11,12):
        return [i/100 for i in range(1,13)]
    if k in (6,7):
        return list(range(5,46,5))
    if k in (8,9,10):
        return list(range(-12,31,3))
    raise ValueError('unexpected figure')


def value(x,y,query,eps):
    """Prefer a matching vertex. Otherwise interpolate the displayed segment."""
    nearest = min(range(len(x)),key=lambda j:abs(x[j]-query))
    if abs(x[nearest]-query)<=eps:
        return y[nearest],'vertex'
    j = bisect_left(x,query)
    require(0<j<len(x),'would extrapolate')
    u = (query-x[j-1])/(x[j]-x[j-1])
    return y[j-1]+u*(y[j]-y[j-1]),'segment'


def line_values(k,data):
    s = data.decode('latin1')
    frame = s.splitlines()[7].strip().split()
    require(len(frame)==5 and frame[4]=='re','unknown axes frame')
    left,bottom,width,height = map(float,frame[:4])
    require(16<left<20 and 14<bottom<18 and 190<width<200 and 130<height<134,'axis transform')
    lo,hi = LIMITS[k]
    names = SCHEMES if k<11 else LABELS_11 if k==11 else LABELS_12
    palette = COLORS if k<11 else tuple(c for c in PALETTE for _ in range(2))[:len(names)]
    # The two frame borders are drawn with stroke gray 0.149. Keep the
    # full-width data strokes, including flat baselines represented by one segment.
    paths = []
    for m in POLY.finditer(s):
        points = [tuple(map(float,t)) for t in re.findall(r'([\d.-]+) ([\d.-]+) l',m[3])]
        if abs(float(m[1])-left)>.003 or abs(points[-1][0]-width)>.03:
            continue
        color = STROKE.findall(s[:m.start()])[-1]
        if color not in palette:
            continue
        dash = DASH.findall(s[:m.start()])
        paths.append((color,bool(dash and dash[-1]),float(m[1]),float(m[2]),[(0.,0.)]+points))
    require(len(paths)==len(names),('full-width curve count',k,len(paths)))
    out = []
    scale = ticks(k)
    for i,(color,dashed,x0,y0,pts) in enumerate(paths):
        require(color==palette[i],('color',k,i,color))
        if k>=11:
            require(dashed==bool(i%2),('style',k,i,dashed))
        xs = [x0+x-left for x,y in pts]
        ys = [lo+(hi-lo)*(y0+y-bottom)/height for x,y in pts]
        require(all(b>a for a,b in zip(xs,xs[1:])),'non-monotone abscissa')
        require(abs(xs[0])<.003 and abs(xs[-1]-width)<.03,'drawn coverage')
        for j,t in enumerate(scale):
            at = width*(t-scale[0])/(scale[-1]-scale[0])
            y,source = value(xs,ys,at,.003)
            require(lo-.001<=y<=hi+.001,'outside plotted limits')
            out.append(dict(figure=k,method=names[i],ordinal=j,x=t,reading=y,read_as=source))
    return out


def bar_values(data):
    s = data.decode('latin1')
    require(s.splitlines()[7].strip()=='18.496 9.561 195.485 139.114 re','timing axes')
    groups = {}
    pattern = r'([.\d]+ [.\d]+ [.\d]+) rg\s+((?:[-.\d]+ [-.\d]+ [-.\d]+ [-.\d]+ re\s+)+)f'
    for m in re.finditer(pattern,s):
        rows = [tuple(map(float,r.split()[:4])) for r in m[2].strip().splitlines()]
        if len(rows)!=6 or not all(5.8<-r[2]<5.83 and abs(r[1]+r[3]-9.561)<.002 for r in rows):
            continue
        require(m[1] not in groups,'duplicate bar series')
        groups[m[1]]=rows
    require(len(groups)==6,'count of timing series')
    colors = [('0 0.447 0.741','0.478 0.792 1'),('0.573 0.173 0.82','0.804 0.506 0.988'),
              ('0.722 0.027 0.027','1 0.502 0.502')]
    config = [(25,16,3),(15,16,3),(25,48,1)]
    methods = ('AP-NoRIS','AP-AO','MR-S-PA','MR-S-TS','MR-TTS-PA','MR-TTS-TS')
    out=[]
    for (M,N,J),(total,cpu) in zip(config,colors):
        for name,a,b in zip(methods,groups[total],groups[cpu],strict=True):
            require(abs(a[0]-b[0])<.002 and a[1]>b[1]>9.561,'timing overlay')
            out.append(dict(method=name,M=M,N=N,J=J,total_seconds=(a[1]-9.561)*140/139.114,
                            cpu_seconds=(b[1]-9.561)*140/139.114))
    return out


def parse(streams):
    return ([row for k in range(2,13) for row in line_values(k,streams[k])], bar_values(streams[13]))


def from_paper(path):
    from pypdf import PdfReader
    source = json.loads((HERE/'journal.json').read_text('utf8'))
    streams={}
    with path.open('rb') as f:
        pdf = PdfReader(f,strict=False)
        for k in range(2,14):
            item=source['forms'][str(k)]
            page=pdf.pages[item['page']-1]
            data=page['/Resources']['/XObject'][item['resource']].get_object().get_data()
            require(hashlib.sha256(data).hexdigest()==item['sha256'],'different Form or edition')
            streams[k]=data
    return parse(streams)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('pdf',type=Path)
    rows,bars=from_paper(ap.parse_args().pdf)
    expected=json.loads((HERE/'journal.json').read_text('utf8'))
    require(rows==expected['ordinates'] and bars==expected['timings'],'data mismatch')
    print(len(rows),'line readings,',len(bars)*2,'historical timing readings')
