"""Build both supplementary plots from numerical controls and measured SINR."""
import argparse
import csv
from html import escape
import io
from math import ceil, floor, fsum, log10
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import midpoints
import power_check
from audit_run import require,load
from compare_echo import entries
from sense import METHODS,_eta

INK='#122F46'
MUTED='#415E73'
GRID='#D4E0E5'
GREEN='#007466'
BLUE='#2D5FAA'
AMBER='#AB4827'
WHITE='#FFFFFF'


class Figure:
    def __init__(self,h,title,note):
        self.parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="{h}" viewBox="0 0 1080 {h}" role="img" font-family="Segoe UI, Microsoft YaHei, PingFang SC, sans-serif">',
                    '<title>'+escape(title)+'</title><desc>'+escape(note)+'</desc>',
                    f'<rect width="1080" height="{h}" fill="#FFFFFF"/>']
        self.text(44,55,title,31,INK,'start',700)
        self.text(44,92,note,18,MUTED)

    def text(self,x,y,s,size=16,colour=INK,anchor='start',weight=400):
        self.parts.append(f'<text x="{x:.5f}" y="{y:.5f}" font-weight="{weight}" text-anchor="{anchor}" fill="{colour}" font-size="{size}">{escape(str(s))}</text>')

    def line(self,x,y,a,b,colour=GRID,width=1):
        self.parts.append(f'<line x1="{x:.5f}" y1="{y:.5f}" x2="{a:.5f}" y2="{b:.5f}" stroke="{colour}" stroke-width="{width}"/>')

    def dot(self,x,y,r,fill,stroke):
        self.parts.append(f'<circle cx="{x:.5f}" cy="{y:.5f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="2.5"/>')

    def path(self,xy,colour,style):
        points=' '.join(f'{x:.5f},{y:.5f}' for x,y in xy)
        self.parts.append(f'<polyline points="{points}" fill="none" stroke="{colour}" stroke-width="3.4" stroke-linejoin="round" stroke-dasharray="{style}"/>')

    def done(self):
        return ('\n'.join([*self.parts,'</svg>'])+'\n').encode('utf8')


def satellite(folder):
    records=midpoints.summary(folder)
    require(records==(folder/'midpoints.csv').read_bytes(),'11 midpoint results')
    rows=list(csv.DictReader(io.StringIO(records.decode('utf8'))))
    xs=[float(r['cap']) for r in rows]
    ys=[100.*float(r['gain_over_9'])/float(r['direct9']) for r in rows]
    hi=max(.2,ceil(max(ys)*5.)/5.)
    lo=min(0.,floor(min(ys)*5.)/5.)
    if min(ys)>-1.e-9:
        lo=0.
    lo_tick,hi_tick=round(lo*5),round(hi*5)
    fig=Figure(556,'多星多 RIS   /   借用相邻档的相位，能提高多少？',
               '每处均重新设计发射方案。与在本档启动九次相比，纵轴为六人最低信干噪比的相对变化。')
    def X(x): return 127+865*(x-.015)/.1
    def Y(y): return 409-249*(y-lo)/(hi-lo)
    fig.text(44,137,'相对变化  /  %',16,MUTED)
    for k in range(lo_tick,hi_tick+1,max(1,ceil((hi_tick-lo_tick)/8))):
        yy=Y(k/5)
        fig.line(88,yy,1035,yy,MUTED if k==0 else GRID)
        fig.text(75,yy+5,'%.1f'%(k/5),16,MUTED,'end')
    for i,r in enumerate(rows):
        x,y=X(xs[i]),Y(ys[i])
        good=r['outcome']!='close'
        c=GREEN if ys[i]>=0. else AMBER
        if good:
            fig.line(x,Y(0),x,y,c,4)
            fig.text(x,y-16,'%.3f%%'%ys[i],18,c,'middle',700)
        fig.dot(x,y,6,c if good else WHITE,c if good else MUTED)
        fig.text(x,442,'%.3f'%xs[i],16,INK,'middle')
    fig.text(554,483,'受保护站的总干扰限额 / 噪声功率',18,INK,'middle')
    fig.line(44,505,1035,505)
    fig.text(44,536,'实心点达到比较阈值，空心点的差别低于阈值。所有点都重新求解，图中不连线。',16,MUTED)
    return fig.done()


def loss_table(first,second,path):
    inputs=power_check.dataset(first,second)
    d=load(path.read_bytes())
    power_check.verify(inputs,d)
    groups,pool,_=inputs
    ref=pool+d['renewed']+d['restarts']+d['recovered']
    original=entries(groups[0])
    require(len(d['rebalanced'])==2,'the optional endpoint reduction is required')
    target=d['rebalanced'][0]
    frozen=[(v,q['stops']) for v,q,_,_ in original]+[(target['echo'],target['proof']['stops'])]
    def inverse(e):
        return [[(1./v,fsum(a[j] for t,a in enumerate(e) if t!=k)/v)
                 for j,v in enumerate(r)] for k,r in enumerate(e)]
    models=[inverse(u['echo']) for u in ref]
    fixed=[[row[s] for row,s in zip(inverse(v),stops,strict=True)] for v,stops in frozen]
    def fixed_y(lines,z):
        return max(a*z+b for a,b in lines)
    def reference_y(z):
        return min(max(min(a*z+b for a,b in line) for line in model) for model in models)
    rows=[]
    for law in METHODS:
        pieces=d['comparison']['reference_band']['laws'][law]['pieces']
        for i in range(161):
            p=15.+i/8.
            z=1./_eta(p,law)
            y=reference_y(z)
            line=next(t for t in pieces if t['start_dbm']-1.e-10<=p<=t['end_dbm']+1.e-10)
            require(abs((line['slope']*z+line['offset'])/y-1.)<1.e-10,'reference score')
            gaps=[10.*log10(fixed_y(m,z)/y) for m in fixed]
            rows.append([law,p,-10.*log10(y),*gaps])
    bounds=[v['expanded']['worst_db'] for v in d['comparison']['frozen'][:2]]
    bounds.append(target['proof']['worst_db'])
    for k,b in enumerate(bounds):
        require(max(r[k+3] for r in rows)<=b+1.e-8,'sample above the continuous maximum')
    return rows,len(models),bounds


def sensing(rows,n,bounds):
    fig=Figure(928,'滑动面感知   /   只保留一套设置要付出多大代价？',
               f'与可切换的 {n} 套候选比较。曲线越低越好。每条线固定两层相位和九个停点。')
    colours=[AMBER,BLUE,GREEN]
    dash=['9 5','3 4','none']
    names=['直接选一套','兼顾整个区间','扩大参照后再调']
    for i,x in enumerate([47,361,684]):
        fig.path([(x,134),(x+43,134)],colours[i],dash[i])
        fig.text(x+56,140,names[i],18,INK,'start',600)
        fig.text(x+56,168,'全区间最坏差距  %.4f dB'%bounds[i],16,MUTED)
    lo=min(0.,floor(2*min(min(r[3:]) for r in rows))/2.)
    hi=max(.5,ceil(2*max(bounds))/2.)
    for j,law in enumerate(METHODS):
        title=['按单个脉冲重复间隔计算噪声（暂用）','按早期程序计算噪声'][j]
        top=240+313*j
        def X(p): return 100+916*(p-15)/20
        def Y(g): return top+209*(hi-g)/(hi-lo)
        fig.text(44,top-25,title,20,INK,'start',700)
        fig.text(1016,top-25,'最弱回波的信干噪比差距  /  dB',16,MUTED,'end')
        for k in range(round(2*lo),round(2*hi)+1,max(1,ceil(2*(hi-lo)/7))):
            y=Y(.5*k)
            fig.line(100,y,1016,y,GRID if k else MUTED)
            fig.text(87,y+6,'%.1f'%(.5*k),16,MUTED,'end')
        for p in range(15,36,5):
            fig.line(X(p),top+209,X(p),top+214,MUTED)
            fig.text(X(p),top+239,p,16,INK,'middle')
        for k in (0,2,1):
            path=[(X(r[1]),Y(r[3+k])) for r in rows if r[0]==law]
            require(len(path)==161,'power samples')
            fig.path(path,colours[k],dash[k])
    fig.text(551,827,'发射功率  /  dBm',18,INK,'middle')
    fig.line(44,848,1034,848)
    fig.text(44,877,'蓝线和绿线部分重合。差距为负时，这套固定设置在该档优于有限参照集。',16,MUTED)
    fig.text(44,901,'每隔 0.125 dBm 重新计算一次。图例中的最坏差距另按全部分段的边界计算。',16,MUTED)
    return fig.done()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scan',type=Path)
    p.add_argument('first',type=Path)
    p.add_argument('second',type=Path)
    p.add_argument('power',type=Path)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--out',type=Path)
    group.add_argument('--check',type=Path)
    a=p.parse_args()
    if not __debug__:
        p.error('enable assertions')
    chart=satellite(a.scan.resolve())
    data,n,bounds=loss_table(a.first.resolve(),a.second.resolve(),a.power.resolve())
    buf=io.StringIO(newline='')
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(['law','dBm','reference_db','direct_gap_db','robust_gap_db','rebalanced_gap_db'])
    w.writerows(data)
    outputs={'midpoints.svg':chart,'fixed-loss.svg':sensing(data,n,bounds),
             'fixed-loss.csv':buf.getvalue().encode('ascii')}
    if a.out:
        a.out.mkdir()
    for k,v in outputs.items():
        if a.out:
            with (a.out/k).open('xb') as h:
                h.write(v)
        else:
            require((a.check/k).read_bytes()==v,'changed figure or table '+k)
    print('11 midpoints and 322 power scores')


if __name__=='__main__':
    main()
