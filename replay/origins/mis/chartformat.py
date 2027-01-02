"""Small offline SVG helpers. Figures use physical values from the CSV tables."""
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np
from aperture import HERE,need,read
sys.path.insert(0,str(HERE.parent/'hotspot'))
from plots import Canvas,axis,curve,INK,MUTED,GREY,BG,GREEN,ORANGE,BLUE,GOLD,PURPLE

COLORS=[GREEN,ORANGE,BLUE,PURPLE,GOLD,INK]
COOL=('#edf7f7','#b8dedc','#53aca7','#127676','#083f4d')
HOT=('#132841','#205477','#187d83','#49a58d','#9ec878','#efd378','#f79350','#c44033')


def ramp(stops,fraction):
    raw=np.clip(fraction,0.,1.)*(len(stops)-1)
    j=min(int(raw),len(stops)-2)
    s=raw-j
    a,b=stops[j:j+2]
    return '#'+''.join(f'{round((1-s)*int(a[i:i+2],16)+s*int(b[i:i+2],16)):02x}'for i in (1,3,5))


def rectangle(c,x,y,w,h,fill):
    c.out.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{fill}"/>')


def line(c,xy,x,y,col,width=2.25,solid=True):
    X,Y=xy
    path=' '.join(f'{X(i):.2f},{Y(j):.2f}'for i,j in zip(x,y,strict=True))
    dash='none'if solid else '7 5'
    c.out.append(f'<polyline fill="none" stroke="{col}" stroke-width="{width}" stroke-dasharray="{dash}" points="{path}"/>')


def key(c,x,y,t,col,dash='none',dot=True):
    c.line(x,y,x+27,y,col,2.5,dash)
    if dot:c.dot(x+13,y,col,3.)
    c.label(x+36,y+5,t,14,col,bold=True)


def legend(c,words,x=48,y=110,step=180,colors=COLORS):
    for i,w in enumerate(words):key(c,x+i*step,y,w,colors[i])


def load_table(file,folder=HERE):
    with (folder/(file+'.csv')).open(encoding='utf8')as data:
        return list(csv.DictReader(data))


def ticks(a,step=None,start=0):
    values=[float(x)for x in a if x is not None]
    low=min(values+[start]);top=max(values+[start])
    if step is None:
        z=(top-low)/5
        v=10**math.floor(math.log10(max(1.e-10,z)))
        step=next(y*v for y in (1.,1.5,2.,2.5,3.,4.,5.,6.,8.,10.)if y*v>=z)
    return [i*step for i in range(math.floor(low/step),math.ceil((top+1.e-10)/step)+1)]


def outcome(c,xy,x,y,col,b=3.3):
    curve(c,xy,zip(x,y,strict=True),col,rad=b)


def chartfile(files,output=None):
    d=Path(output)if output else HERE
    if output:d.mkdir(parents=True,exist_ok=False)
    for key,xml in files.items():
        path=d/(key+'.svg')
        data=xml.encode('utf8')
        if output:
            with path.open('xb')as f:f.write(data)
        else:
            need(data==path.read_bytes(),'figure '+key)
        print(path.name)
