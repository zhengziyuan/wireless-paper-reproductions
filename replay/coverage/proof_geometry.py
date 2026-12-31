"""Recover plotted coordinates from the tick labels and compare to computed tables.

Only the new gallery pages are read. This check does not call a renderer
or any optimizer. A pixel tolerance allows for rounding in the SVG text.
"""
import csv
import itertools
import json
import math
from pathlib import Path
import re
from xml.etree import ElementTree as XML
from collections import defaultdict

ROOT=Path(__file__).resolve().parents[1]/'origins'
EPS=.023
NS='{http://www.w3.org/2000/svg}'


def need(cond,*why):
    if not cond:raise ValueError(why)


def read(f):
    with f.open(encoding='utf8',newline='')as stream:
        return list(csv.DictReader(stream))


def affine(ticks,sign=1):
    """Fit a map from printed values to viewport coordinates."""
    pairs=list(ticks)
    need(len(pairs)>=2,'axis',pairs)
    x,y=zip(*pairs)
    xu=sum(x)/len(x);yu=sum(y)/len(y)
    k=sum((a-xu)*(b-yu)for a,b in pairs)/sum((a-xu)**2 for a in x)
    need(k*sign>0,'axis direction',pairs)
    result=lambda a:yu+k*(float(a)-xu)
    need(max(abs(result(a)-b)for a,b in pairs)<EPS,'inconsistent tick text',pairs)
    return result


def number(t):
    return re.fullmatch(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?',t,re.I)


def poly(node):
    xy=[float(s)for s in re.split('[, ]+',node.get('points').strip())]
    need(len(xy)%2==0,'pairs')
    return list(zip(xy[::2],xy[1::2],strict=True))


def styles(a):
    return (a.get('stroke','none').lower(),a.get('stroke-dasharray','none'))


class Page:
    def __init__(self,source):
        self.source=source.name
        self.doc=XML.fromstring(source.read_bytes())
        self.width=float(self.doc.get('width'));self.height=float(self.doc.get('height'))
        self.words=[(float(a.get('x')),float(a.get('y')),a.get('text-anchor','start'),a.text.strip())
                    for a in self.doc.iter(NS+'text')if a.text and a.text.strip()]
        self.values=[(x,y,p,float(t))for x,y,p,t in self.words if number(t)]
        self.checked=0;self.worst=0.
        self.curves=0
        self.paths=[v for v in self.doc.iter(NS+'polyline')]
        self.dots=[(float(q.get('cx')),float(q.get('cy')),q) for q in self.doc.iter(NS+'circle')if 'cx'in q.attrib]
        self.markers=[(*map(float,m.groups()),a)for a in self.doc.iter(NS+'g')
          if (m:=re.fullmatch(r'translate\(([-.0-9]+),([-.0-9]+)\)',a.get('transform','')))]
        self.text=' '.join(' '.join(s.split())for x,y,p,s in self.words)

    def ticks(self,left,top,right,bottom,dx=12,dy=5,gutter=23,reverse=False):
        y=[(v,b-dy)for a,b,p,v in self.values if p=='end'and abs(a-left+dx)<.2 and top-.2<=b-dy<=bottom+.2]
        x=[(v,a)for a,b,p,v in self.values if p=='middle'and abs(b-bottom-gutter)<.2 and left-.2<=a<=right+.2]
        return affine(x,-1 if reverse else 1),affine(y,-1)

    def measure(self,expected,x,y):
        err=max(abs(expected[0]-x),abs(expected[1]-y))
        need(math.isfinite(err) and err<EPS,self.source,self.checked,'coordinate',expected,x,y,err)
        self.checked+=1;self.worst=max(err,self.worst)

    def curve(self,xy,values,color=None,dash=None):
        line=self.paths[self.curves]
        self.curves+=1
        expected=list(values)
        coords=poly(line)
        need(len(coords)==len(expected)>0,self.source,'sample count',self.curves,len(coords),len(expected))
        stroke,d=styles(line)
        need((color is None or stroke==color)and(dash is None or d==dash),
             self.source,'legend mapping',self.curves,stroke,d)
        for (x,y),(a,b)in zip(expected,coords,strict=True):
            self.measure((xy[0](x),xy[1](y)),a,b)

    def summary(self,extra=None):
        need(self.checked and self.curves==len(self.paths),self.source,'series count',self.curves,len(self.paths))
        return dict(file=self.source,coordinates=self.checked,curves=self.curves,
               largest_pixel_error=round(self.worst,6),**(extra or {}))


def ma(root=ROOT):
    base=root/'ma';report=[]
    series=['convergence','power','factor','area','users','spatial','position','grid']
    figures=[(3,4),(5,6),(7,8),(9,10),(11,12),(13,14,15,16),(17,18),(19,20)]
    G,B,R,V,T='#007362','#245b9a','#b14c30','#744995','#966a13'
    for name,ids in zip(series,figures,strict=True):
        p=Page(base/'plots'/(name+'.svg'))
        n=0
        for f in ids:
            need(f'Fig. {f} 'in p.text,'caption',f)
            rows=read(base/'curves'/f'fig{f:02d}.csv')
            lanes=defaultdict(list)
            for r in rows:
                need(int(r['figure'])==f and float(r['value'])>=-1.e-8,'rate',r)
                lanes[int(r['panel']),r['curve']].append((float(r['x']),float(r['value'])))
            for j in range(1 if 5<=f<=8 or 13<=f<=16 else 2):
                a=82+600*(n%2);b=193+361*(n//2);n+=1
                xy=p.ticks(a,b,a+514,b+(278 if 5<=f<=8 else 258))
                lines=[]
                if f in (3,4):
                    panel=[6,100][j]
                    lines=[(panel,k,c,d)for k,c,d in [('MC',G,0),('minorant',B,0),('statistical',V,1)]]
                elif f in (5,6,7,8,11,12):
                    panel=[6,8][j] if f>=11 else (4 if f==8 else 6)
                    keys=['MA-MRT','MA-ZF','FPA-MRT','FPA-ZF','FPA-OPT']
                    lines=[(panel,k,c,int(k.startswith('FPA')))for k,c in zip(keys,[G,B,R,V,T],strict=True)]
                    if f>=11:lines.pop()
                elif f in (9,10,17,18):
                    panel=([100,6]if f<11 else[6,4])[j]
                    lines=[(panel,('MA-'if f<11 else '')+m,c,0)for m,c in [('MRT',G),('ZF',B)]]
                elif f<=16:
                    lines=[(z,m,c,d)for z,c in [(5,R),(10,B),(15,G)]for d,m in enumerate(['iid','bessel','sinc'])]
                else:
                    start=['MRT','ZF'][j]+'_'
                    lines=[(4 if f==19 else 6,start+k,c,d)for k,c,d in [('grid',G,0),('coordinate',B,0),('joint',R,1)]]
                for key,method,col,style in lines:
                    vals=lanes.pop((key,method))
                    need(len(set(x for x,y in vals))==len(vals),'duplicate abscissa')
                    p.curve(xy,sorted(vals),col,['none','7 5','2 6'][style])
            need(not lanes,'unplotted MA',f,list(lanes))
        report.append(p.summary())
    need(sum(p['coordinates']for p in report)==29732,'MA count')
    return report

def isac(root=ROOT):
    base=root/'isac'
    rows=read(base/'revised.csv');reports=[];scores={}
    names=['Rot+Rot','Rot+Fix','Rot+None','Fix+Rot','Fix+Fix','Fix+None']
    scans=['BS/90','BS/45','BS/0','BS/no RIS','RIS/45','RIS/0']
    colors=['#006e60','#b7451e','#2067ad','#74438d','#926300','#973949']
    for f in range(2,18):
        p=Page(base/'charts'/f'revised-{f:02d}.svg')
        name='utility'if f in (2,3,8,11,14)else 'nmse'if f in (6,7,10,13,16)else 'rate'
        subset=[r for r in rows if int(r['figure'])==f]
        p.paths=[v for v in p.paths if v.get('stroke-width')=='2.2']
        ids=names if f<14 else scans if f<17 else [names[i]for i in (0,1,3,4)]
        need({r['scheme']for r in subset}==set(ids) and f'Fig. {f:02d}'in p.text,'caption and methods',f)
        xy=p.ticks(100,201,1259,593,dy=4,gutter=26,reverse=f==17)
        for j,k in reversed(list(enumerate(ids))):
            group=[r for r in subset if r['scheme']==k]
            need(len(group)==(37 if f==17 else 11 if f>=14 else 5),'axis length')
            data=[]
            for r in sorted(group,key=lambda t:float(t['coordinate'])):
                u,r0,n,rho=map(float,[r['utility'],r['rate'],r['nmse'],r['rho']])
                need(abs(u-r0+rho*n)<1.e-8 and n>=0. and 0.<=n<=1.+1.e-9 and
                     int(r['channels'])==100 and r['quantity']==name,'metric',r)
                x=float(r['x']);y=float(r['y'])
                need(y==float(r[name]) and x==float(r['nmse'if f==17 else 'coordinate']),'axes',f,k)
                tup=(u,r0,n,rho)
                need(scores.setdefault(int(r['id']),tup)==tup,'same chosen state',r['id'])
                data.append((x,y))
            p.curve(xy,data,colors[j],'8 4' if j>=3 else 'none')
        reports.append(p.summary())
    need(sum(x['coordinates']for x in reports)==len(rows)==706,'ISAC count')
    return reports


def close(a,b):return math.isclose(float(a),float(b),abs_tol=1.e-10,rel_tol=1.e-10)


def coop(root=ROOT):
    base=root/'coop/updated'
    reports=[];rows=read(base/'curves.csv')
    ap='AP-AO';s='MR-S-TS';u='MR-TTS-TS'
    styles0={ap:('#007367','none'),s:('#7648aa','none'),u:('#a94910','none')}
    used=set()
    need(len(rows)==1360,'cooperative display table')
    for f in range(2,13):
        p=Page(base/f'figure-{f:02d}.svg')
        data=[q for q in rows if int(q['figure'])==f]
        for r in data:
            sinr=[float(r['sinr_'+str(j)])for j in range(1,7)]
            low=min(sinr);rate=sum(math.log2(1.+v)for v in sinr)
            need(close(r['minimum'],low) and close(r['sum_rate'],rate) and
                 close(r['value'],rate if f==12 else low),'individual SINRs',r)
            if f<4:need(close(10.**(.1*float(r['x'])),r['watts']),'dBW')
            if f in (4,5,11,12):need(close(r['x'],r['limit']),'protection')
            if f in (6,7):need(close(r['x'],r['cells']),'subsurface count')
            if f in (8,9,10):need(close(r['x'],r['ground_db']),'terrestrial factor')
        for i in range(4):
            a=106+690*(i%2);bottom=454+357*(i//2)
            xy=p.ticks(a,bottom-220,a+572,bottom)
            if f<=10:
                keys=[['AP-NoRIS',ap],['MR-S-NoRIS','MR-S-PA',s],['MR-TTS-NoRIS','MR-TTS-PA',u],[ap,s,u]][i]
                for mode in keys:
                    style=styles0.get(mode,('#526672','7 5')if 'NoRIS'in mode else ('#175baf','9 4'))
                    z=[t for t in data if t['scheme']==mode]
                    used.update(map(id,z))
                    p.curve(xy,sorted((float(t['x']),t['value'])for t in z),*style)
            else:
                for lat,h in [(0,4),(1.25,6),(1.25,4)]+([(2.5,6),(2.5,4)]if f==11 else []):
                    z=[t for t in data if int(t['leo_db'])==20*(i%2) and t['scheme']==(ap if i<2 else u)
                          and float(t['latitude'])==lat and int(t['rows'])==h]
                    used.update(map(id,z))
                    color={0:'#007367',1.25:'#175baf',2.5:'#a94910'}[lat]
                    p.curve(xy,sorted((float(t['x']),t['value'])for t in z),color,'8 5' if lat and h==4 else 'none')
        reports.append(p.summary())
    need(len(used)==len(rows),'all cooperative points')
    p=Page(base/'figure-13.svg')
    samples=read(base/'clock-summary.csv')
    need(len(samples)==24 and sum(int(r['calls'])for r in samples)==30892,'timings')
    for r in samples:
        i=int(r['layout'])
        x=40+690*(i%2);y=181+357*(i//2)
        X=affine((math.log10(v),a)for a,b,k,v in p.values if k=='middle' and abs(b-y-63)<.2 and x<a<x+600)
        [mid]=[b-5 for a,b,k,t in p.words if t==r['scheme'] and abs(a-x-18)<.2 and y+75<b<y+320]
        for clock,off in [('wall',-5.5),('cpu',5.5)]:
            Y=mid+off
            lo,mark,hi=[X(math.log10(float(r[clock+'_'+j+'_ms'])))for j in ('min','median','max')]
            need(lo<=mark<=hi,'clock order')
            [z]=[t for t in p.doc.iter(NS+'line')if abs(float(t.get('y1'))-Y)<.01
                   and abs(float(t.get('y2'))-Y)<.01 and x<float(t.get('x1'))<x+650]
            p.measure((lo,hi),float(z.get('x1')),float(z.get('x2')))
            [(a,b)]=[(a,b)for a,b,m in p.markers if abs(b-Y)<.02 and x<a<x+650]
            p.measure((mark,Y),a,b)
    reports.append(p.summary())
    return reports


def inspect(root=ROOT, names=('ma', 'isac', 'coop')):
    functions = {'ma': ma, 'isac': isac, 'coop': coop}
    return {name: functions[name](root) for name in names}


if __name__ == '__main__':
    import argparse
    mapping = {'two-timescale-ma': 'ma', 'rotatable-isac': 'isac', 'cooperative-satcom': 'coop'}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paper', choices=sorted(mapping))
    selected = parser.parse_args().paper
    for name, items in inspect(names=[mapping[selected]] if selected else mapping.values()).items():
        print(name, len(items), 'charts,', sum(z['coordinates'] for z in items),
              'coordinates,', sum(z.get('physical_map_cells', 0) for z in items), 'field samples,',
              'max coordinate error (pixels)', max(z['largest_pixel_error'] for z in items))
