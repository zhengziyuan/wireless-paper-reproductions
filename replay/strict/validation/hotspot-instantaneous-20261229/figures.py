"""Generate comparison charts entirely from the released numerical readings."""
from html import escape
from math import ceil,log2
from pathlib import Path
import json
from chapter_summary import HERE,ORDER,FIVE,SOURCE,PER_HU,TIME_ORDER,load_rows,hu
from instant import read
INK = '#162E43'
GRAY = '#526678'
TEAL = '#00746D'
ORANGE = '#BA4321'
BLUE = '#315B9C'
PAPER = '#FFFFFF'


class Chart:
    def __init__(self, title, subtitle, height):
        self.parts = [
            f'<svg xmlns="http' f'://www.w3.org/2000/svg" viewBox="0 0 1080 {height}" width="1080" height="{height}">',
            f'<title>{escape(title)}</title><desc>{escape(subtitle)}</desc>',
            f'<rect width="1080" height="{height}" fill="white"/>',
            '<g font-family="Segoe UI,Arial,sans-serif">',
        ]
        self.label(36, 44, title, 28, weight=700)
        self.label(37, 72, subtitle, 15, color=GRAY)

    def label(self, x, y, label, size=13, color=INK, anchor='start', weight=400):
        self.parts.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" '
                          f'fill="{color}" font-weight="{weight}">{escape(str(label))}</text>')

    def line(self, points, color, width=2, dash=''):
        data = ' '.join(f'{x:.2f},{y:.2f}' for x, y in points)
        d = f' stroke-dasharray="{dash}"' if dash else ''
        self.parts.append(f'<polyline points="{data}" stroke="{color}" stroke-width="{width}"{d} '
                          'stroke-linejoin="round" fill="none"/>')

    def dot(self, x, y, color, r=3.5):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')

    def axes(self, left, top, w, h, xvals, yvals, title):
        X = lambda x: left+w*(x-xvals[0])/(xvals[-1]-xvals[0])
        Y = lambda y: top+h-h*(y-yvals[0])/(yvals[-1]-yvals[0])
        self.label(left, top-14, title, 16, weight=650)
        for y in yvals:
            self.line([(left, Y(y)), (left+w, Y(y))], '#DEE6EB', 1)
            self.label(left-11, Y(y)+4, y, 12, GRAY, 'end')
        for x in xvals:
            self.label(X(x), top+h+19, x, 12, GRAY, 'middle')
        self.line([(left, top), (left, top+h), (left+w, top+h)], '#99AEBB', 1)
        return X, Y

    def legend(self, x, y, color, label, dash=''):
        self.line([(x, y), (x+32, y)], color, 3, dash)
        self.label(x+41, y+5, label, 15)

    def finish(self):
        return '\n'.join(self.parts+['</g></svg>', ''])



PURPLE='#77469D'
PALETTE=dict(NoRIS=BLUE,RandRIS='#9B6407',AO20=INK,TwoStage=TEAL,AO100=ORANGE,AO=ORANGE)
LABELS=dict(NoRIS='No RIS',RandRIS='Random RIS',AO20='AO 20',TwoStage='Two-stage',AO100='AO 100',AO='AO')
def methods(c,names):
    for j,key in enumerate(names):
        c.legend(42+199*j,111,PALETTE[key],LABELS[key])


def histogram(X,Y,values):
    """Draw the empirical CDF as horizontal and vertical segments."""
    s=sorted(values)
    p=[]
    for i,v in enumerate(s):
        x=X(v)
        p.extend(((x,Y(i/len(s))),(x,Y((i+1)/len(s)))))
    return p

def traces(report,refs):
    c=Chart('Figures 2 and 3 / Convergence and timing',
           'Six hotspot users, 20 dB. Lines are simulated means. Dots show readings from the chapter at the labeled iterations.',764)
    methods(c,SOURCE[:3])
    X,Y=c.axes(81,182,605,244,list(range(0,121,20)),[0,5,10,15,20],'Sum rate in bit/s/Hz')
    for k,tag in enumerate(SOURCE[:3]):
        report2=report['figure2'][tag]
        c.line([(X(j),Y(y))for j,y in enumerate(report2['mean'])],PALETTE[tag],2.8)
        for x,y in zip(refs['x'],report2['readings'],strict=True):
            c.dot(X(x),Y(y),PALETTE[tag],4)
    c.label(382,470,'Completed updates',14,GRAY,'middle')
    c.label(739,168,'Traces reaching each update',16,weight=600)
    for row,col in enumerate(('Step','Direct','Random','AO')):
        c.label([779,860,952,1035][row],201,col,13,GRAY,'end')
    for i,j in enumerate(refs['x']):
        v=[j]+[report['figure2'][t]['observed'][j]for t in SOURCE[:3]]
        for k,x in enumerate(v):
            c.label([779,860,952,1035][k],231+i*30,x,14,INK if not k else PALETTE[SOURCE[k-1]],'end')
    c.line([(36,491),(1044,491)],'#CCD8E0',1)
    c.label(39,525,'Reported CPU time and measured elapsed time in seconds',18,weight=600)
    c.label(39,551,'Separate execution environments. Capped primary trajectories are included. Interrupted clocks are omitted.',14,GRAY)
    for j,text in enumerate(('Two-stage phase','Two-stage total','AO phase','AO total')):
        c.label(505+j*169,586,text,14,INK,'end',600)

    items=report['figure3']['groups']
    for i,tag in enumerate(('chapter','saved','new')):
        y=618+31*i
        if i==0:
            label='Paper at U = 6'
            v=items['saved']['readings']
        else:
            label=('Earlier CLARABEL' if i==1 else 'New direct updates')+f"   /   n = {items[tag]['N']}"
            v=items[tag]['estimates']
        c.label(39,y,label,15)
        for j,t in enumerate(v):
            c.label(505+j*169,y,f'{t:.3f}',15,INK,'end')
    c.label(39,731,'The convergence mean holds each final value after stopping. The table at right counts traces before any extension.',14,GRAY)
    return c.finish()


def empirical(report,rows):
    c=Chart('Figures 4b and 5 / Joint user rate at 20 dB',
        'Each line uses 1,000 observed sum rates. Dots mark the chapter readings at cumulative probabilities 0.10, 0.50 and 0.90.',851)
    methods(c,FIVE)
    v=report['endpoints']
    q=v['figure5']
    curves={k:[r['observations'][ORDER.index(k)][1] for r in rows]for k in FIVE}
    right=5*ceil(max(21,max(max(x)for x in curves.values()))/5)
    X,Y=c.axes(77,177,934,318,list(range(0,right+1,5)),[0,.2,.4,.6,.8,1.],'Empirical probability')
    for k in FIVE:
        col=PALETTE[k]
        c.line(histogram(X,Y,curves[k]),col,2.5)
        for item in q[k]:
            c.dot(X(item['reading']),Y(item['p']),INK,6.4)
            c.dot(X(item['reading']),Y(item['p']),'#FFFFFF',5.4)
            c.dot(X(item['reading']),Y(item['p']),col,4.5)
    c.label(540,541,'Sum rate in bit/s/Hz',15,GRAY,'middle')
    c.label(40,585,'Figure 4b / U = 6',17,weight=600)
    for x,t in zip((414,600,794,1008),('Chapter','Simulation','Difference','Figure 5 median'),strict=True):
        c.label(x,585,t,15,GRAY,'end',600)
    for j,k in enumerate(FIVE):
        y=622+j*37
        c.legend(41,y,PALETTE[k],LABELS[k])
        for n,h in enumerate(('readings','estimates','signed')):
            x=[414,600,794][n];value=v['figure4b'][h][j]
            c.label(x,y+4,f'{value:.4f}',15,INK,'end')
        c.label(1008,y+4,format(q[k][1]['known_quantile'],'.4f'),15,INK,'end')
    c.label(40,818,'Differences subtract the chapter reading. The sensitivity run extending the RGD cap is tabulated separately.',14,GRAY)
    return c.finish()


def per_user(report,rows):
    c=Chart('Figures 6 and 7 / Rate per user',
        'Each observation is a rate in bit/s/Hz. The four distributions pool six users over 1,000 channels. Users on one channel are dependent.',961)
    methods(c,FIVE)
    q=report['endpoints']
    values=q['figure6']['bars']
    high=ceil(max(max(max(x['estimates']),max(x['readings'])) for x in values))
    X,Y=c.axes(81,172,925,209,list(range(1,7)),list(range(0,high+1)),'Figure 6 / Mean by user index')
    for i,key in enumerate(FIVE):
        color=PALETTE[key]
        for u,(a,b) in enumerate(zip(values[i]['estimates'],values[i]['readings'],strict=True),1):
            x=X(u)+(i-2)*17
            c.line([(x,Y(0)),(x,Y(a))],color,11)
            c.line([(x-6,Y(b)),(x+6,Y(b))],INK,2)
    c.label(540,427,'Bars show simulated means. Black ticks show the six published ordinates per method.',14,GRAY,'middle')
    curves={k:[x for r in rows for x in hu(r['observations'][ORDER.index(k)])]for k in PER_HU}
    xmax=2*ceil(max(14,max(map(max,curves.values())))/2)
    X,Y=c.axes(81,502,509,255,list(range(0,xmax+1,2)),[0,.2,.4,.6,.8,1.],'Figure 7 / Empirical probability')
    c.line([(X(log2(3)),Y(0)),(X(log2(3)),Y(1))],GRAY,1.5,'3 4')
    for k in PER_HU:
        c.line(histogram(X,Y,curves[k]),PALETTE[k],2.5)
    c.label(330,806,'Individual rate in bit/s/Hz',14,GRAY,'middle')

    c.label(642,487,'Mean rates in the disputed panels',16,weight=600)
    for x,t in ((838,'7a'),(919,'7b'),(1025,'Computed')):
        c.label(x,527,t,14,GRAY,'end',600)
    g=q['figure7']
    for j,k in enumerate(PER_HU):
        y=570+j*44
        c.label(641,y,LABELS[k],15,PALETTE[k],weight=600)
        a,b=g['7a']['legend'],g['7b']['legend']
        for x,v in [(838,a['readings'][j]),(919,b['readings'][j]),(1025,a['estimates'][j])]:
            c.label(x,y,format(v,'.3f'),15,INK,'end')
    c.label(641,755,'7a   /   File 20 dB, caption 10 dB',14,GRAY)
    c.label(641,781,'7b   /   File 10 dB, caption 20 dB',14,GRAY)
    c.line([(36,838),(1044,838)],'#CCD8E0',1)
    c.label(38,876,'The dashed marker is log₂(3), as plotted. The protected-user constraint applies to ten other users.',15,weight=600)
    c.label(38,908,'Both source labels are retained. The simulation uses the 20 dB satellite factor throughout.',14,GRAY)
    return c.finish()


def plots(q,rows,refs):
    if len(rows)!=q['population']or len(rows)!=1000:
        raise ValueError('Charts require the full 1,000 indices')
    return {'iterations':traces(q,refs['readings']['2']),'sum-cdf':empirical(q,rows),'hu-cdf':per_user(q,rows)}


if __name__=='__main__':
    r=plots(read(HERE/'comparison.json'),load_rows(),read(HERE/'reference.json'))
    for k,svg in r.items():
        assert svg==(HERE/(k+'.svg')).read_text('utf8')
    print('Three comparisons checked.')

