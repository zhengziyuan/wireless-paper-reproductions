"""Original SVG panels drawn only from summary.csv and targets.csv."""
import argparse
import csv
import math
from pathlib import Path
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape

ROOT=Path(__file__).resolve().parent
INK='#162b3e'
MUTED='#4e6579'
RULE='#d7e1e9'
BLUE='#355a95'
AMBER='#ac4b1b'
TEAL='#006d68'
ORCHID='#78529d'
WHITE='#ffffff'


class Plot:
    def __init__(self,w,h,title,desc):
        self.body=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img">',
            f'<title>{escape(title)}</title><desc>{escape(desc)}</desc>',
            f'<rect width="{w}" height="{h}" fill="{WHITE}"/>',
            '<g font-family="Segoe UI, Arial, sans-serif">']
        self.text(54,45,title,27,INK,heavy=True)
        self.text(54,75,desc,15,MUTED)

    def text(self,x,y,label,size=14,color=INK,anchor='start',heavy=False):
        self.body.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" '+
            f'font-weight="{650 if heavy else 400}" fill="{color}" text-anchor="{anchor}">'+
            f'{escape(str(label))}</text>')

    def line(self,x,y,u,v,color=RULE,stroke=1.):
        self.body.append(f'<line x1="{x:.2f}" x2="{u:.2f}" y1="{y:.2f}" y2="{v:.2f}" '+
            f'stroke="{color}" stroke-width="{stroke}"/>')

    def point(self,x,y,color,kind=0,size=5.):
        if kind==0:
            self.body.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{size}" fill="{color}"/>')
        elif kind==1:
            self.body.append(f'<rect x="{x-size:.2f}" y="{y-size:.2f}" width="{2*size}" height="{2*size}" '+
                f'stroke-width="2" fill="{WHITE}" stroke="{color}"/>')
        elif kind==2:
            self.body.append(f'<polygon points="{x-size:.2f},{y+size:.2f} {x+size:.2f},{y+size:.2f} '+
                f'{x:.2f},{y-size:.2f}" fill="{color}"/>')

    def horizontal(self,left,right,top,bottom,domain,step,base=True):
        low=math.floor((min(domain)-.15)/step)*step
        high=math.ceil((max(domain)+.15)/step)*step
        xx=lambda v:left+(v-low)*(right-left)/(high-low)
        for tick in range(low,high+1,step):
            x=xx(tick)
            self.line(x,top,x,bottom,MUTED if tick==0 else RULE)
            self.text(x,bottom+22,tick,13,MUTED,'middle')
        if base:self.line(left,bottom,right,bottom,MUTED)
        return xx

    def finish(self):
        return '\n'.join(self.body+['</g>','</svg>',''])


def rows(path):
    with path.open(encoding='utf8',newline='')as f:return list(csv.DictReader(f))


def trial(data,stem):
    selected=[]
    for name,row in data.items():
        if not name.startswith(stem+'_'):continue
        v=row[0]if isinstance(row,list)else row
        if v['selected']=='1':selected.append(name)
    if len(selected)!=1:raise ValueError('require one final trial '+stem)
    return selected[0]


def scores(folder):
    data={v['design']:v for v in rows(folder/'summary.csv')}
    paired=rows(folder/'mesh-contrast.csv')[0]['trial']
    groups=[('ANALYTIC SCHEDULE',[('analytic','Starting phases'),(trial(data,'grid'),'Finite grid'),
           (trial(data,'move'),'Continuous pilot'),(trial(data,'flooranalytic'),'With power floors')]),
            ('SINR 851 SCHEDULE',[('sinr851','Starting phases'),('exchange','Exchange'),
           (trial(data,'floor851'),'With power floors'),(paired,'Further grid tuning')])]
    entries=[data[k]for _,items in groups for k,_ in items]
    h=345+len(entries)*48
    p=Plot(1200,h,'Peak suppression and target detectability',
            'Two frozen nine-position schedules   /   400 + 256 phase elements   /   added phase-search budgets vary by method')
    p.point(61,112,BLUE,1)
    p.text(76,117,'60 × 60 grid')
    p.point(233,112,TEAL)
    p.text(248,117,'Continuous lower bound')
    p.point(524,112,ORCHID,2,6)
    p.text(540,117,'SINR including noise and eight interfering echoes')
    p.text(243,165,'Weakest peak ratio (dB)',17,INK,heavy=True)
    p.text(728,165,'Grid',14,BLUE,'end',True)
    p.text(800,165,'Sector',14,TEAL,'end',True)
    p.text(861,165,'Weakest SINR (dB)',17,INK,heavy=True)
    ratios=[float(v[k])for v in entries for k in ('grid_db','lower_db')]
    sinr=[float(v['weakest_sinr_db'])for v in entries]
    y=184;end=h-92
    x1=p.horizontal(243,636,y,end,ratios,4)
    span=max(sinr+[0.])-min(sinr+[0.])
    x2=p.horizontal(861,1072,y,end,sinr+[0.],5 if span<30 else 10)
    for title,items in groups:
        p.text(54,y+22,title,13,MUTED,heavy=True)
        y+=39
        for name,label in items:
            v=data[name];y+=16
            hi=float(v['grid_db']);lo=float(v['lower_db'])
            sn=float(v['weakest_sinr_db'])
            power=v['protected']=='1'
            p.text(54,y+5,label,15,TEAL if power else INK,heavy=power)
            p.line(x1(lo),y,x1(hi),y,'#94afb9',3.)
            p.point(x1(hi),y,BLUE,1)
            p.point(x1(lo),y,TEAL,0,4.4)
            p.text(728,y+5,f'{hi:.2f}',15,BLUE,'end')
            p.text(800,y+5,f'{lo:.2f}',15,TEAL,'end',True)
            p.line(x2(0.),y,x2(sn),y,'#d1c1df',3.)
            p.point(x2(sn),y,ORCHID,2,6.)
            p.text(1142,y+5,f'{sn:+.2f}',15,ORCHID,'end',True)
            y+=32
    p.text(54,h-30,'Floors protect all nine starting echo powers. Each displayed sector interval has width at most 0.001 dB.',14,MUTED)
    return p.finish()


def profiles(folder):
    table=rows(folder/'targets.csv')
    data={}
    for v in table:data.setdefault(v['design'],[]).append(v)
    sets=[('Analytic','analytic','move','flooranalytic'),('SINR 851','sinr851','exchange','floor851')]
    p=Plot(1200,756,'Power retained at each target',
        'Change from the same scheduled starting phase pair   /   each marker uses the same target direction and displacement')
    for x,k,name,color in ((61,0,'No echo floor',AMBER),(287,1,'With power floors',TEAL)):
        p.point(x,112,color,k)
        p.text(x+15,117,name,15)
    p.text(573,117,'0 dB means the starting power is retained.',15,MUTED)
    domain=[0.]
    results=[]
    for title,origin,open_tag,guard_tag in sets:
        groups=[]
        for tag in (open_tag,guard_tag):
            trial_data=data[tag if tag=='exchange'else trial(data,tag)]
            delta=[10.*math.log10(float(v['signal'])/float(v['baseline_signal']))for v in trial_data]
            if len(delta)!=9 or any(int(v['target'])!=k for k,v in enumerate(trial_data)):
                raise ValueError('all nine displacements')
            if tag==guard_tag and min(delta)<-1.e-7:raise ValueError('power threshold')
            domain.extend(delta)
            groups.append(delta)
        results.append((title,origin,groups))
    for j,(title,origin,groups)in enumerate(results):
        x=54+j*578
        p.text(x,164,title+' schedule',19,INK,heavy=True)
        p.text(x,193,'Azimuth, polar',13,MUTED)
        p.text(x+124,193,'Echo power change (dB)',14,MUTED)
        p.text(x+440,193,'Free',13,AMBER,'end',True)
        p.text(x+514,193,'Floors',13,TEAL,'end',True)
        tick=5 if max(domain)-min(domain)<30 else 10
        xx=p.horizontal(x+124,x+354,211,662,domain,tick)
        for k,v in enumerate(data[origin]):
            y=235+k*50
            p.text(x,y+5,f"{int(float(v['azimuth']))}°,  {int(float(v['polar']))}°",15)
            a,b=groups[0][k],groups[1][k]
            p.line(xx(a),y-4,xx(b),y+4,'#b1c3c9',2.)
            p.point(xx(a),y-4,AMBER);p.point(xx(b),y+4,TEAL,1,4.)
            p.text(x+440,y+5,f'{a:+.2f}'if abs(a)>=.005 else '0.00',14,AMBER,'end')
            p.text(x+514,y+5,f'{b:+.2f}'if abs(b)>=.005 else '0.00',14,TEAL,'end')
    p.text(54,725,'Only the desired echo is constrained. Interference can change independently. Full powers and SINR are listed in targets.csv.',14,MUTED)
    return p.finish()


def local_chart(folder):
    table=rows(folder/'local-gain.csv')
    groups=[]
    for stem,tag,color,symbol in (('flooranalytic','Analytic',BLUE,1),('floor851','SINR 851',TEAL,0)):
        vals=[v for v in table if v['design'].startswith(stem+'_')]
        if len(vals)!=8:raise ValueError('phase radii')
        groups.append((tag,color,symbol,vals))
    p=Plot(1170,590,'How much can a short phase update gain?',
        'Fixed positions and per-target power floors   /   upper limits from admissible rivals and an analytical curvature remainder')
    for i,(tag,color,symbol,_)in enumerate(groups):
        p.point(95+190*i,116,color,symbol)
        p.text(108+190*i,121,tag+' schedule',15)
    x0,y0=95,163
    x1,y1=644,473
    p.text(x0,y0-16,'Upper bound on peak ratio gain (dB)',14,MUTED)
    lo=math.floor(min(math.log10(float(v['maximum_gain_db']))for v in table)-.08)
    hi=math.ceil(max(math.log10(float(v['maximum_gain_db']))for v in table)+.08)
    xx=lambda x:x0+(x1-x0)*(math.log10(x)+3)/3.
    yy=lambda y:y1-(y1-y0)*(math.log10(y)-lo)/(hi-lo)
    for k in range(lo,hi+1):
        y=yy(10.**k)
        p.line(x0,y,x1,y)
        p.text(x0-12,y+5,format(10.**k,'.0e')if k< -4 else format(10.**k,'g'),13,MUTED,'end')
    for v in (.001,.003,.01,.03,.1,.3,1.):
        x=xx(v);p.line(x,y0,x,y1)
        p.text(x,y1+23,format(v,'g'),13,MUTED,'middle')
    for tag,color,symbol,values in groups:
        for v in values:
            p.point(xx(float(v['rms_degrees'])),yy(float(v['maximum_gain_db'])),color,symbol,5.2)
    p.text((x0+x1)/2,530,'RMS phase change over 656 elements (degrees)',15,INK,'middle')
    p.text(727,132,'Numerical upper limits',18,INK,heavy=True)
    for x,s,col in ((813,'RMS (°)',MUTED),(967,'Analytic (dB)',BLUE),(1115,'851 (dB)',TEAL)):
        p.text(x,168,s,14,col,'end',True)
    p.line(725,181,1115,181)
    for i,(a,b)in enumerate(zip(groups[0][3],groups[1][3],strict=True)):
        y=207+i*39
        p.text(813,y,f"{float(a['rms_degrees']):.5f}",14,INK,'end')
        for r,x,c in ((a,967,BLUE),(b,1115,TEAL)):
            p.text(x,y,f"{float(r['maximum_gain_db']):.4g}",15,c,'end')
    p.text(54,565,'Both axes use logarithmic scales. Each marker bounds all feasible changes within the stated radius at that saved design.',14,MUTED)
    return p.finish()


def scan_change(folder):
    table=rows(folder/'mesh-contrast.csv')
    if len(table)!=10 or table[0]['scope']!='weakest':raise ValueError('paired grid study')
    p=Plot(1180,806,'What changes after tuning only the finite scan?',
       'Extra phase optimization on 60 × 60 directions   /   same nine displacements and all nine power floors   /   changes in dB')
    fields=[('grid_change_db','60 × 60 scan',BLUE,1),
            ('dense_change_db','121 × 121 scan',ORCHID,2),
            ('sector_change_lower_db','Continuous sector',TEAL,0)]
    for j,(_,label,color,symbol)in enumerate(fields):
        p.point(60+j*192,115,color,symbol)
        p.text(74+j*192,120,label,15)
    p.text(54,172,'Azimuth, polar',14,MUTED)
    p.text(225,172,'Change relative to the protected 851 design',15,INK,heavy=True)
    for j,(_,label,color,_)in enumerate(fields):
        p.text(912+100*j,172,('Grid','Dense','Sector')[j],14,color,'end',True)
    values=[[float(row[k])for k,_,_,_ in fields]for row in table]
    vals=[0.]+[z for r in values for z in r]
    span=max(vals)-min(vals)
    face=1 if span<8 else 2 if span<17 else 5 if span<40 else 10
    xx=p.horizontal(225,802,192,692,vals,face)
    x0=xx(0.)
    p.line(x0,192,x0,692,MUTED,1.3)
    for index,(z,d)in enumerate(zip(table,values,strict=True)):
        title='Weakest of nine'if not index else f"{int(float(z['azimuth']))}°,  {int(float(z['polar']))}°"
        y=216+50*index
        p.text(54,y+5,title,15,INK,heavy=not index)
        p.line(xx(min(d)),y,xx(max(d)),y,'#b6cbd2',2.)
        for j,(value,(_,_,color,symbol))in enumerate(zip(d,fields,strict=True)):
            p.point(xx(value),y+7*(j-1),color,symbol,5.)
            p.text(912+100*j,y+5,f'{value:+.3f}' if abs(value)>=.0005 else '0.000',14,color,'end',not index)
    p.text(54,752,'The first row compares minima. Each remaining row follows the same target before and after the extra search.',14,MUTED)
    p.text(54,777,'The sector marker is a lower bound on the change. The numerical table includes both endpoints of every interval.',14,MUTED)
    return p.finish()


def draw(folder=ROOT):
    outputs={'tradeoff.svg':scores(folder),'echo-change.svg':profiles(folder),
             'local-gain.svg':local_chart(folder)}
    if (folder/'mesh-contrast.csv').is_file():outputs['mesh-change.svg']=scan_change(folder)
    for svg in outputs.values():
        root=ET.fromstring(svg)
        for child in root.iter():
            if child.tag.split('}')[-1]not in ('svg','title','desc','g','text','line','rect','circle','polygon'):
                raise ValueError('unexpected SVG feature')
    return outputs


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=ROOT)
    parser.add_argument('--output',type=Path,help='a fresh directory')
    a=parser.parse_args()
    outputs=draw(a.input)
    if a.output:a.output.mkdir(parents=True,exist_ok=False)
    for name,data in outputs.items():
        if a.output:(a.output/name).write_bytes(data.encode())
        elif (a.input/name).read_text(encoding='utf8')!=data:raise ValueError(name)
        print(name,len(data.encode()))
