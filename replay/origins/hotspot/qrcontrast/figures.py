"""Draw paired QT and full-design selection results using only simulation outputs."""
from pathlib import Path
from xml.sax.saxutils import escape
import xml.etree.ElementTree as ET
import argparse
import csv
import io
import math

from results import HERE, PREVIOUS, read, rows, need, ALL

INK='#19344A'
MUTED='#486174'
GRID='#D5E1E5'
PAPER='#F2F7F8'
BLUE='#325F9B'
TEAL='#00756B'
ORANGE='#B44924'
PURPLE='#6E4B93'
COL=dict(zip(ALL,(ORANGE,PURPLE,BLUE,TEAL),strict=True))
DASH=dict(zip(ALL,('none','8 4','2 4','none'),strict=True))
LAB=dict(zip(ALL,('Shifted · strict','Shifted · domain','Direct · strict','Direct · domain'),strict=True))


class Canvas:
    def __init__(self,h,title,sub):
        self.rows=[
            f'<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="{h}" viewBox="0 0 1180 {h}" role="img">',
            f'<title>{escape(title)}</title><desc>{escape(sub)}</desc>',
            '<rect width="1180" height="100%" fill="white"/>',
            '<g font-family="Segoe UI, Arial, sans-serif">']
        self.text(48,48,title,29,INK,650)
        self.text(48,82,sub,16,MUTED)
        self.line(48,105,1132,105)

    def text(self,x,y,txt,size=15,col=INK,w=400,anchor='start'):
        self.rows.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{col}" '
                         f'font-weight="{w}" text-anchor="{anchor}">{escape(str(txt))}</text>')

    def line(self,x1,y1,x2,y2,col=GRID,w=1,dash='none'):
        self.rows.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                         f'stroke="{col}" stroke-width="{w}" stroke-dasharray="{dash}"/>')

    def dot(self,x,y,col,r=4):
        self.rows.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{col}"/>')

    def area(self,x,y,w,h):
        self.rows.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{PAPER}" rx="6"/>')

    def finish(self):
        txt='\n'.join([*self.rows,'</g></svg>'])+'\n'
        ET.fromstring(txt)
        return txt


def path(c,left,title,subtitle,sets,lo,hi,step):
    width=458
    top=242
    height=219
    x=lambda i:left+(i-1)*width/99
    y=lambda v:top+height*(hi-v)/(hi-lo)
    c.text(left,192,title,20,INK,650)
    c.text(left,217,subtitle,14,MUTED)
    for v in range(lo,hi+1,step):
        c.line(left,y(v),left+width,y(v))
        c.text(left-12,y(v)+5,v,14,MUTED,400,'end')
    for j in [1,20,40,60,80,100]:
        c.line(x(j),top,x(j),top+height,GRID,.7)
        c.text(x(j),top+height+24,j,14,MUTED,400,'middle')
    c.line(x(20),top,x(20),top+height,MUTED,1.25,'4 4')
    for key,values in sets:
        need(len(values)==100 and min(values)>=lo and max(values)<=hi,'curve bounds')
        pts=' '.join(f'{x(i):.2f},{y(v):.2f}' for i,v in enumerate(values,1))
        c.rows.append(f'<polyline points="{pts}" fill="none" stroke="{COL[key]}" stroke-width="2.5" '
                      f'stroke-linejoin="round" stroke-dasharray="{DASH[key]}"/>')
        for j in (20,100):
            c.dot(x(j),y(values[j-1]),COL[key],3)
    c.text(left+.5*width,513,'Completed cycles',15,MUTED,400,'middle')


def difference(x):
    if 0. < abs(x) < 1.e-5:
        return f'{x:+.4e}'
    return f'{x:+.6f}'


def selector(data,s):
    prior=rows(PREVIOUS/'trajectory.csv')
    q={}
    for k,l in zip(ALL,('legacy','domain','strict','domain'),strict=True):
        bank=prior if k.startswith('affine_') else data
        q[k]=[x for x in bank if x['method']==l]
        need([int(x['step']) for x in q[k]]==list(range(1,101)),'ordered cycles')
    c=Canvas(974,'When a weak stream changes the phase decision',
             'Six hotspot users  /  20 dB  /  100 W  /  1,000 shared channels  /  2,000 Gaussian proposals and the incumbent per cycle')
    for j,k in enumerate(ALL):
        x=72+279*j
        c.line(x,136,x+43,136,COL[k],2.6,DASH[k])
        c.text(x+54,141,LAB[k],16,COL[k],650)
    rates=[(k,[float(row['rate']) for row in q[k]]) for k in ('affine_strict','domain','affine_domain','strict')]
    lower=2*math.floor(min(min(v) for _,v in rates)/2)
    upper=2*math.ceil(max(max(v) for _,v in rates)/2)
    path(c,91,'A    Mean sum rate','bit/s/Hz after both updates',rates,lower,upper,2)
    fails=[(k,[int(v['rejected']) for v in q[k]]) for k in ('affine_strict','strict')]
    ceiling=max(100,100*math.ceil(max(max(v) for _,v in fails)/100))
    path(c,659,'B    Incumbents given zero points','Channels per cycle under the two strict tests',fails,0,ceiling,100)
    c.line(48,543,1132,543)
    c.text(50,579,'C    Use the same expression for both thresholds',20,INK,650)
    c.text(50,608,'The direct test forms b from each received field. It scores valid terms using log1p(b) before summing across users.',15,MUTED)
    c.area(49,628,1080,43)
    columns=[69,409,570,758,934,1105]
    for j,label in enumerate(('Paired difference','After 20','After 100','Higher','Tied','Lower')):
        c.text(columns[j],655,label,15,INK,650,'end' if j else 'start')
    for i,(a,b,title) in enumerate([('domain','strict','Direct domain − strict'),
                                     ('strict','affine_strict','Strict direct − shifted'),
                                     ('domain','affine_domain','Domain direct − shifted'),
                                     ('affine_domain','affine_strict','Shifted domain − strict')]):
        early=s['contrasts'][a+'20-'+b+'20']
        end=s['contrasts'][a+'100-'+b+'100']
        y=701+39*i
        c.text(columns[0],y,title,16,INK,550)
        values=(difference(early['mean']),difference(end['mean']),end['better'],end['tied'],end['worse'])
        for x,v in zip(columns[1:],values,strict=True):
            c.text(x,y,v,16,TEAL if i==0 else INK,550,'end')
    c.line(48,843,1132,843)
    c.text(50,873,'Mean differences are in bit/s/Hz. Counts use cycle 100 with a tie tolerance of 0.0000001 bit/s/Hz.',15,MUTED)
    c.text(50,901,'Strict requires b > 0. The domain rule requires b > −1. The shifted versions compare an affine value with 1 or 0.',15,MUTED)
    c.text(50,929,'Similar paths overlap. Each pair shares proposals until its first different choice. The curves retain every draw.',15,MUTED)
    return c.finish()


def portfolio(s):
    c=Canvas(808,'Does the extra phase search change service?',
             'Complete beam and surface designs are compared per channel. Each choice retains the six rates of a single design.')
    p=s['pools']
    methods=s['baselines']
    series=[]
    for k,title in [('Joint','Joint'),('AO','Alternating'),('prior_three','Prior three'),
                    ('strict_three','Direct strict + two'),('domain_three','Direct domain + two'),
                    ('scaled_three','Rescaled strict + two'),('direct_four','Both direct + two'),('complete','All seven')]:
        if k in methods:
            r=methods[k]
            rate=r['rate']['mean']
        else:
            r=p[k]
            rate=r['selected']['mean']
        series.append((title,rate,r['silent']['mean']*100))
    c.text(50,152,'Search pool',17,INK,650)
    c.text(334,152,'Mean sum rate  /  bit/s/Hz',17,INK,650)
    c.text(784,152,'Silent user share  /  %',17,INK,650)
    low=math.floor(min(v for _,v,_ in series)*10)/10
    high=math.ceil(max(v for _,v,_ in series)*10)/10
    x=lambda v:334+254*(v-low)/(high-low)
    z=lambda t:784+240*t/25
    need(max(v for _,_,v in series)<25 and high>low, 'pool range')
    for i in range(5):
        v=low+(high-low)*i/4
        c.line(x(v),177,x(v),549)
        c.text(x(v),573,f'{v:.3f}',14,MUTED,400,'middle')
    for v in range(0,26,5):
        c.line(z(v),177,z(v),549)
        c.text(z(v),573,v,14,MUTED,400,'middle')
    for i,(name,mean,silent) in enumerate(series):
        y=197+48*i
        col=TEAL if i in (4,5,7) else BLUE
        c.text(50,y+6,name,17,INK,600)
        c.line(334,y,x(mean),y,col,4)
        c.dot(x(mean),y,col,5)
        c.text(700,y+6,f'{mean:.6f}',16,col,600,'end')
        c.line(784,y,z(silent),y,ORANGE,4)
        c.dot(z(silent),y,ORANGE,5)
        c.text(1118,y+6,f'{silent:.2f}',16,ORANGE,600,'end')
    c.line(48,609,1132,609)
    c.text(50,645,'The two share solvers are Alternating and Joint. The prior three add the archived shifted-domain QT design.',15,MUTED)
    c.text(50,674,'All seven add the rescaled strict test to four QT paths and the share solvers. Near ties can assign different users.',15,MUTED)
    c.text(50,703,'A user rate below 0.0000001 bit/s/Hz counts as silent. The denominator is 6,000 user–channel pairs.',15,MUTED)
    c.area(49,727,1080,51)
    gain=p['complete']['minus_prior_three']
    c.text(65,759,f"All seven minus the prior three    {difference(gain['mean'])} bit/s/Hz    /    {gain['better']} gains above tolerance in 1,000 draws",17,TEAL,650)
    return c.finish()


def gates(s,prior,q):
    c=Canvas(1644,'Test the sign before adding one',
             'Same six-user channels, surrogate, solver budget and random streams  /  100 complete cycles  /  Rates in bit/s/Hz')
    c.text(50,147,'1    Compare the two tests on unshifted b',21,INK,650)
    c.text(50,176,'Both paths use log1p(b). The incoming phase is the first candidate. A strict rejection assigns zero to the whole vector.',15,MUTED)
    for j,(key,title,formula) in enumerate([
        ('strict','Strict test in binary64','All six b > 0'),
        ('domain','Full logarithm domain','All six b > −1')]):
        x=49+554*j
        c.area(x,205,527,169)
        c.text(x+23,242,title,20,COL[key],650)
        c.text(x+498,242,formula,16,COL[key],550,'end')
        for z,step in enumerate(('20','100')):
            m=s['methods'][key+step]
            y=294+z*45
            c.text(x+23,y,'Cycle '+step,16,MUTED)
            c.text(x+127,y,f"{m['mean']:.6f}",21,INK,650)
            c.text(x+497,y,f"[{m['low']:.4f}, {m['high']:.4f}]",16,INK,500,'end')
    diff=s['contrasts']['domain100-strict100']
    c.text(50,421,'Full domain minus sign test at cycle 100',19,INK,600)
    c.text(1130,421,f"Mean  {diff['mean']:+.7f}     95% interval  [{diff['low']:+.7f}, {diff['high']:+.7f}]",18,TEAL,650,'end')
    c.text(50,456,f"Paired draws    {diff['better']} higher      {diff['tied']} tied      {diff['worse']} lower",17,INK,550)
    c.text(1130,456,f"Different choices at least once    {s['split']} / 1,000",16,MUTED,550,'end')
    c.line(49,491,1130,491)
    c.text(50,534,'2    Separate the arithmetic effect',21,INK,650)
    c.text(50,568,'An older reconstruction folded 1 into an affine constant. Testing that rounded z against 1 can reject a positive b.',15,MUTED)
    c.area(49,591,1082,96)
    shifted=s['contrasts']['affine_domain100-affine_strict100']
    c.text(69,629,'Shifted domain minus shifted strict',18,INK,600)
    c.text(1110,629,f"Mean  {shifted['mean']:+.7f}     95% interval  [{shifted['low']:+.7f}, {shifted['high']:+.7f}]",18,ORANGE,650,'end')
    c.text(69,664,'This second difference also reflects rounding in the reconstructed test. It cannot isolate the original gate.',15,MUTED)
    c.text(50,739,'3    Inspect the first split of two shifted-control paths',21,INK,650)
    c.text(50,772,'At the incoming phase the weakest b is positive. Both examples round to 1 when the unit offset is added.',15,MUTED)
    headings=['Draw','Cycle','User','Minimum b','Rounded 1 + b','Shifted strict','Test b > 0']
    x=[60,185,303,414,609,831,1013]
    for j,v in enumerate(headings):
        c.text(x[j],822,v,15,INK,650)
    c.line(49,839,1130,839)
    for i,draw in enumerate((0,973)):
        z=next(r for r in prior if int(r['draw'])==draw and r['role']=='incumbent' and r['stored_rejected']=='True')
        b=float(z['min_b'])
        need(b>0 and 1.+b==1. and z['strict']=='True','positive archived weak stream')
        fields=[draw,z['cycle'],z['weak_user'],f'{b:.6e}','1','Reject','Accept']
        for j,v in enumerate(fields):
            col=ORANGE if j==5 else TEAL if j==6 else INK
            c.text(x[j],878+48*i,v,17,col,600 if j>4 else 450)
    c.line(49,963,1130,963)
    counts=s['stats']['strict']['counts']
    c.text(50,1008,'On the new strict path',18,INK,600)
    c.text(50,1046,f"{counts['rounded_incumbent']:,} positive incoming minima round to 1 after the shift across {s['n']*s['cycles']:,} channel–cycles.",16,TEAL,600)
    c.line(49,1086,1130,1086)
    c.text(50,1132,'4    A genuine negative log term on a shared physical state',21,INK,650)
    k=q['negative_user']
    candidate=q['state']['choices'][1]
    gain=q['physical'][1]-q['physical'][0]
    c.text(50,1170,f"Draw {q['draw']}, cycle {q['cycle']}    /    Candidate {candidate} has b = {q['minimum'][candidate]:.6f} for user {k}. All six log arguments remain positive.",15,MUTED)
    c.text(50,1208,f"Strict test    {q['strict_accepted']:,} proposals accepted    /    Incoming phase retained at {q['physical'][0]:.6f} bit/s/Hz",17,BLUE,600)
    c.text(50,1246,f"Full domain    {q['domain_accepted']:,} accepted    /    Updated phase gives {q['physical'][1]:.6f} bit/s/Hz    /    Gain  {gain:+.6f}",17,TEAL,600)
    c.text(50,1284,'This example was selected after inspecting the first batch. Its gain is a single update on one draw.',15,MUTED)
    c.line(49,1316,1130,1316)
    extra=s['underflow']
    r=s['contrasts']['domain100-scaled100']
    c.text(50,1358,'5    Check products too small for double precision',21,INK,650)
    c.text(50,1396,'If a nonzero auxiliary gives b = 0 through underflow, test the sign after dividing out its magnitude.',15,MUTED)
    c.text(50,1434,f"Additional paths    {extra['replayed']}    /    Unchanged by nesting    {extra['identical']}    /    Restored incumbents    {extra['events']['recovered_first']}",16,INK,600)
    c.text(50,1472,'Full domain minus rescaled strict at 100',17,INK,600)
    c.text(1130,1472,f"Mean  {r['mean']:+.7f}     95% interval  [{r['low']:+.7f}, {r['high']:+.7f}]",18,TEAL,650,'end')
    c.text(50,1510,f"Paired draws    {r['better']} higher      {r['tied']} tied      {r['worse']} lower",16,INK,550)
    c.line(49,1541,1130,1541)
    c.text(50,1580,'Intervals for means use 1,000 draws. Contrasts use within-draw differences. Ties allow 0.0000001 bit/s/Hz.',15,MUTED)
    c.text(50,1611,'Results are conditional on this model and finite search. A truly zero stream still fails the original strict test.',15,MUTED)
    return c.finish()


def render(files):
    import json
    trajectory=list(csv.DictReader(io.StringIO(files['trajectory.csv'])))
    stats=json.loads(files['statistics.json'])
    pools=json.loads(files['portfolio.json'])
    prior=list(csv.DictReader(io.StringIO(files['precedent.csv'])))
    return {'selector.svg':selector(trajectory,stats),'portfolio.svg':portfolio(pools),'gates.svg':gates(stats,prior,json.loads(files['decision.json']))}


def verify(folder=HERE,save=False):
    files={k:(folder/k).read_text(encoding='utf8') for k in ('trajectory.csv','statistics.json','portfolio.json','precedent.csv','decision.json')}
    for name,text in render(files).items():
        if save:
            with (folder/name).open('x',encoding='utf8',newline='') as out:
                out.write(text)
        else:
            need((folder/name).read_bytes()==text.encode('utf8'),name)
    return 3


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path,default=HERE)
    cli.add_argument('--save',action='store_true')
    q=cli.parse_args()
    print(verify(q.folder,q.save),'charts')
