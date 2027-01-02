"""Draw the numerical results directly from the open physical tables."""
import argparse
import csv
import math
from pathlib import Path
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape
import numpy as np
from rounding_tables import HERE,REFERENCE,TOTAL,read,aligned,need

INK='#172d3d'
MUTED='#51687b'
GRID='#dce5eb'
A='#b2501f'
B='#006b68'
C='#345f9b'
D='#6c5094'


def number(v):
    return format(float(v),'.3f').rstrip('0').rstrip('.') or '0'


def rows(path):
    return list(csv.DictReader(path.read_text(encoding='utf8').splitlines()))


def diagram(folder):
    z=read(folder/'statistics.json')
    v=rows(folder/'trajectory.csv')
    pairs=rows(folder/'paired.csv')
    ref=aligned(REFERENCE)
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="812" viewBox="0 0 1120 812" role="img">',
      '<title>Physical 4b control with two phase selectors</title>',
      '<desc>Paired mean rates, incumbent rejection counts, and ordered final differences across 1000 matched channels.</desc>',
      '<rect width="1120" height="812" fill="#ffffff"/>',
      '<g font-family="Segoe UI, Arial, sans-serif">']
    def text(x,y,label,size=14,fill=INK,anchor='start',bold=False):
        parts.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" '+
           f'fill="{fill}" font-weight="{650 if bold else 400}">{escape(str(label))}</text>')
    def line(x,y,a,b,color=GRID,stroke=1,dash=''):
        parts.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{a:.2f}" y2="{b:.2f}" '+
            f'stroke="{color}" stroke-width="{stroke}" stroke-dasharray="{dash or "none"}"/>')
    def legend(x,y,k,color,dash=''):
        line(x,y-5,x+27,y-5,color,3,dash)
        text(x+36,y,k,14)
    def axes(x,y,w,h,minimum,maximum,step,xticks,xtitle,yt):
        def xx(i):return x+w*i/100
        def yy(value):return y+h*(maximum-value)/(maximum-minimum)
        text(x-6,y-15,yt,13,MUTED)
        for value in np.arange(minimum,maximum+step*.25,step):
            line(x,yy(value),x+w,yy(value),MUTED if abs(value)<1.e-9 else GRID)
            text(x-13,yy(value)+5,number(value),13,MUTED,'end')
        for i in xticks:
            line(xx(i),y+h,xx(i),y+h+5,MUTED)
            text(xx(i),y+h+22,i,13,MUTED,'middle')
        text(x+w/2,y+h+45,xtitle,14,MUTED,'middle')
        def draw(arr,color,dash='',width=2.4):
            need(len(arr)>1 and min(arr)>=minimum-1.e-8 and max(arr)<=maximum+1.e-8,'chart range')
            points=' '.join(f'{xx(100*j/(len(arr)-1)):.2f},{yy(value):.2f}'for j,value in enumerate(arr))
            parts.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="{width}" '+
              f'stroke-linejoin="round" stroke-linecap="round" stroke-dasharray="{dash or "none"}"/>')
        return draw,xx,yy
    text(60,47,'Phase selection at the physical 4b setting',28,INK,bold=True)
    text(60,76,'6 hotspot users   /   10 m radius   /   100 W   /   20 dB   /   1,000 matched channels   /   2,000 Gaussian trials per QT step',15,MUTED)
    legend(70,115,'Affine z above 1 gate',A)
    legend(307,115,'QT + SDR, log domain',B)
    legend(563,115,'Alternating shares and phases',C,'8 6')
    legend(862,115,'Joint updates',D,'2 5')
    paths=[[z['initial']['mean']]+[float(r['rate'])for r in v if r['method']==k]for k in ('legacy','domain')]
    paths.extend(ref['methods'][k]['mean_path'][:101]for k in ('Alternating','Joint'))
    need(all(len(arr)==101 for arr in paths),'matched cycle axis')
    low=2*math.floor(min(map(min,paths))/2.)
    high=2*math.ceil(max(map(max,paths))/2.)
    draw,x,y=axes(83,168,963,203,low,high,2,range(0,101,10),'Completed cycles',
                  'Mean hotspot sum rate in bit/s/Hz')
    line(x(20),168,x(20),371,MUTED,1,'4 5')
    for u,color,dash in zip(paths,(A,B,C,D),('','','8 6','2 5'),strict=True):
        draw(u,color,dash)
        for step in (20,100):
            parts.append(f'<circle cx="{x(step):.2f}" cy="{y(u[step]):.2f}" r="3.2" fill="{color}"/>')
    text(83,455,'Affine test after adding one',18,INK,bold=True)
    text(617,455,'Final difference across matched channels',18,INK,bold=True)
    legend(84,483,'Incumbent rejected',A)
    legend(307,483,'Incumbent retained',D,'4 4')
    text(617,483,'Log domain minus affine gate after 100 cycles',14,MUTED)
    counts=[r for r in v if r['method']=='legacy']
    draw,_,_=axes(83,531,421,151,0,100,25,range(0,101,20),'Completed cycles','Share of channels (%)')
    for key,color,dash in [('rejected',A,''),('stayed',D,'4 4')]:
        draw([0.]+[100*float(row[key])/TOTAL for row in counts],color,dash)
    diff=np.sort([float(q['delta100'])for q in pairs])
    span=max(float(np.ptp(diff)),.01)
    raw=span/4
    mag=10**math.floor(math.log10(raw))
    step=next(v*mag for v in (1,2,2.5,5,10)if v*mag>=raw)
    low=step*math.floor(min(0,float(diff[0]))/step)
    high=step*math.ceil(max(0,float(diff[-1]))/step)
    if low==high:low=-step;high=step
    draw,_,_=axes(617,531,429,151,low,high,step,range(0,101,20),'Ordered channel percentile','Paired gain in bit/s/Hz')
    draw(diff,B)
    r=z['contrasts']['domain100-legacy100']
    line(62,751,1054,751)
    text(62,781,f"Mean gain {r['mean']:+.4f} bit/s/Hz     |     95% paired interval [{r['low']:.4f}, {r['high']:.4f}]     |     {r['wins']} wins, {r['ties']} ties, {r['losses']} losses",15,INK)
    parts.extend(['</g>','</svg>',''])
    return '\n'.join(parts)


def figures(folder=HERE):
    return {'selector.svg':diagram(folder)}


def validate(charts):
    for name,body in charts.items():
        need(name.endswith('.svg') and body.count('http')==1 and '<!'not in body,'local SVG')
        root=ET.fromstring(body)
        need(all(tag.tag.split('}')[-1]in ('svg','title','desc','rect','g','text','line','polyline','circle')
                 for tag in root.iter()),'safe SVG elements')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=HERE)
    parser.add_argument('--save',action='store_true')
    opt=parser.parse_args()
    charts=figures(opt.folder)
    validate(charts)
    for key,svg in charts.items():
        path=opt.folder/key
        if opt.save:
            with path.open('xb')as stream:stream.write(svg.encode())
        else:
            need(path.read_bytes()==svg.encode(),'chart reproducibility')
        print(path.name,len(svg))
