"""Make the instantaneous-CSI figures from per-draw releases."""
import math
import csv
import json
from pathlib import Path
from itertools import groupby
from plots import (Canvas, axis, curve, INK, GREY, MUTED, BG, GREEN,
                   PURPLE, BLUE, ORANGE, GOLD)

ROOT=Path(__file__).resolve().parent
PAPER=('Direct','Random','AO20','TwoStage','Alternating')
REFINED=('Trust','Joint','Polished')
NAME=dict(zip(PAPER+REFINED,('No RIS','Random','AO 20','Two-stage','AO 100',
                               'Curvature','Joint','AO + joint')))
COL=dict(zip(PAPER+REFINED,(BLUE,GOLD,'#783f75',ORANGE,GREEN,'#117197',INK,'#5a6c14')))
UNIT='Sum rate (bit/s/Hz)'


def bank(panel,index,prefix='panel'):
    path=ROOT/'channels'/f'{prefix}-{panel}-{index}.json'
    return json.loads(path.read_bytes())


def data(name):
    with (ROOT/f'channel-{name}.csv').open(encoding='utf8',newline='')as f:
        return list(csv.DictReader(f))


def head(title,description,h=620,methods=PAPER,marks=True):
    c=Canvas(1152,h,title,description)
    x=34
    for k in methods:
        col=COL[k]
        c.line(x,110,x+25,110,col,2.7)
        c.dot(x+12.5,110,col,3.5)
        c.label(x+32,115,NAME[k],14,col,bold=True)
        x+=max(129,50+9*len(NAME[k]))
    if marks:
        c.dot(967,110,MUTED,6,True)
        c.label(983,115,'Paper reading',14,MUTED)
    return c


def note(c,h,a,b):
    c.label(32,h-47,a,15)
    c.label(32,h-22,b,14,MUTED)
    return c.finish()


def ticks(y,step,include_zero=False):
    v=list(y)
    return [round(n*step,7)for n in range(0 if include_zero else math.floor(min(v)/step),
                                           max(1,math.ceil(max(v)/step))+1)]


def sweeps(which):
    a=which=='4'
    t=data('panels')
    c=head('Figure 4    |    How many users share the hotspot?' if a else
           'Figure 8    |    As the satellite link becomes more deterministic',
           'Instantaneous CSI    /    Mean hotspot sum rate in bit/s/Hz    /    Shared channels across the five methods',638)
    for i,j in enumerate('ab'):
        rows=[r for r in t if r['panel']==which+j and r['scheme']in PAPER]
        if a:
            caption=['4a     Wide layout    ·    11.76 dB','4b     Close layout    ·    19.96 dB'][i]
            xlabel='Hotspot users'
            step=5-i
        else:
            caption=['8a     Six users','8b     One user'][i]
            xlabel='Satellite Rician factor  (nominal dB)'
            step=[8,2][i]
        x=sorted(set(int(r['abscissa'])for r in rows))
        y=ticks((float(r[k])for r in rows for k in ('paper','average')),step,True)
        xy=axis(c,73+567*i,201,470,294,caption,x,y,xlabel)
        for k in PAPER:
            z=[r for r in rows if r['scheme']==k]
            curve(c,xy,[(int(r['abscissa']),float(r['paper']))for r in z],COL[k],'paper',6.5)
            curve(c,xy,[(int(r['abscissa']),float(r['average']))for r in z],COL[k],'points',3.2)
    if a:
        return note(c,638,'Each point uses 1,000 draws. The channel geometry can change as users enter or leave.',
                    'The linear Rician factors are 15 and 99. The archive-only replay uses its own sample counts.')
    return note(c,638,'Linear ratios are powers of two. The axis rounds each doubling to 3 dB, following the paper.',
                'At the largest ratio in 8b, two draws fail admission for the protected users. All methods use the same 998 draws.')


def trajectories():
    v=data('iterations')
    lines=('Direct','Random','Alternating','Joint')
    c=head('Figure 2    |    Convergence on the close layout',
           'Mean hotspot sum rate in bit/s/Hz    /    Six users    /    1,000 draws    /    Satellite Rician ratio 99',624,lines)
    for i,(lo,hi,xx,title)in enumerate(((0,120,20,'From initialization to step 120'),
                                  (20,100,10,'Optimizing the surface    /    Steps 20–100'))):
        part=[r for r in v if r['scheme']in lines[i*2:] and lo<=int(r['step'])<=hi]
        yy=ticks((float(r[k])for r in part for k in ['mean','reading']if r[k]),1 if i else 4,i==0)
        xy=axis(c,77+564*i,198,467,287,title,range(lo,hi+1,xx),yy,'Solver step')
        for k in lines[i*2:]:
            z=[r for r in part if r['scheme']==k]
            curve(c,xy,[(int(r['step']),float(r['reading']))for r in z if r['reading']],COL[k],'paper',6)
            xyvals=[(int(r['step']),float(r['mean']))for r in z]
            curve(c,xy,xyvals,COL[k],'line')
            for x,y in xyvals:
                if x%20==0:c.dot(xy[0](x),xy[1](y),COL[k],3)
    return note(c,624,'Direct and random surfaces use active power updates. AO uses alternating blocks. Joint updates phases and power shares.',
            'Each method retains its own step counter. The AO trajectory ends at step 100. See the table for the longer joint run.')


def runtime():
    data3=data('timing')
    labels=('TwoStage','phase','Alternating','AO_phase')
    c=Canvas(1152,620,'Figure 3    |    Where does solver time go?',
        'Six close-layout experiments    /    1,000 channels per batch    /    The two timing conventions have separate axes.')
    names=['Two-stage total','Two-stage phase','AO total','AO phase']
    for i,(k,t)in enumerate(zip(labels,names)):
        x=38+i*229
        c.line(x,110,x+34,110,[ORANGE,GREEN][i//2],2.8,'6 4' if i%2 else 'none')
        c.label(x+42,115,t,14,[ORANGE,GREEN][i//2],bold=True)
    for i,(key,title)in enumerate([('historical_seconds','Paper    /    CPU time  (s)'),
                                   ('elapsed_ms_per_channel','New batches    /    Time per channel  (ms)')]):
        rows=[r for r in data3 if r['scheme']in labels]
        peak=max(float(r[key])for r in rows)
        step=next(k for k in (.1,.25,.5,1,2,5,10,15,20,25,40,60,90,150)if peak<=6*k)
        xy=axis(c,73+i*567,198,470,287,title,range(1,7),ticks([peak],step,True),'Hotspot users')
        for j,k in enumerate(labels):
            z=[r for r in rows if r['scheme']==k]
            curve(c,xy,[(int(r['users']),float(r[key]))for r in z],
                  [ORANGE,GREEN][j//2],'dashed' if j%2 else 'points',3.4)
    return note(c,620,'The phase update is included in each total. Python measures elapsed time for a vectorized batch on one host.',
           'Batch time divided by admitted channels is a throughput cost. It does not predict latency for one independent channel.')


def cdf_curve(c,xy,values,tone,precision=2):
    # Compress consecutive equal horizontal pixels. Both ends of each
    # empirical jump remain visible at the precision used by the SVG.
    v=sorted(round(xy[0](x),precision)for x in values)
    points=[];n=0
    for x,group in groupby(v):
        left=n
        n+=sum(1 for _ in group)
        points.extend(f'{x:.2f},{xy[1](r/len(v)):.2f}' for r in (left,n))
    c.out.append(f'<polyline points="{" ".join(points)}" stroke="{tone}" stroke-width="2.3" fill="none"/>')


def distribution():
    q=bank('4b',6)
    z=data('quantiles')
    c=head('Figure 5    |    Distribution of the total rate',
           'Six users    /    1,000 close-layout channels    /    Empirical cumulative probability',642)
    v=q['raw']
    xt=ticks([x for k in PAPER for x in v[k]]+[float(r['reading'])for r in z if r['reading']],2)
    xy=axis(c,83,198,693,309,'Distribution across channel draws',xt,[0,.2,.4,.6,.8,1.],UNIT)
    for col,t in zip([945,1020,1102],['10%','50%','90%']):
        c.label(col,211,t,14,MUTED,'end',True)
    c.label(824,170,'Quantiles    /    bit/s/Hz',16,bold=True)
    c.label(824,211,'Method',14,MUTED,bold=True)
    for j,k in enumerate(PAPER):
        value=[r for r in z if r['scheme']==k]
        cdf_curve(c,xy,v[k],COL[k])
        curve(c,xy,[(float(r['reading']),float(r['probability']))for r in value],COL[k],'paper',5.7)
        y=253+j*56
        c.line(825,y-25,1109,y-25)
        c.label(824,y,NAME[k],13,COL[k],bold=True)
        for col,row in zip([945,1020,1102],value):
            c.label(col,y,'%.2f'%float(row['empirical']),13,anchor='end')
    return note(c,642,'Each distribution sums the rates of all six users within one channel realization before sorting.',
           'Open rings mark the paper’s 10th, 50th and 90th percentiles. Repeated rates use the empirical inverse CDF.')


def user_bars():
    v=data('bars')
    c=head('Figure 6    |    How much service reaches each user?',
           'Six users    /    Satellite Rician ratio 99    /    1,000 channels    /    Bars show the sample mean.',639)
    for j,title in enumerate(['Rate by user    /    bit/s/Hz','Probability of a silent channel']):
        x=77+563*j
        y=ticks((float(r[k])for r in v if r['scheme']in PAPER for k in ('mean','reading')if r[k]),1,True)
        xy=axis(c,x,199,467,292,title,range(1,7),[0,.2,.4,.6,.8,1]if j else y,'Hotspot user',(0.5,6.5))
        for i,k in enumerate(PAPER):
            for r in v:
                if r['scheme']!=k:continue
                xx=xy[0](int(r['user']))+12*(i-2)
                yy=xy[1](float(r['silent']if j else r['mean']))
                c.line(xx,xy[1](0),xx,yy,COL[k],10)
                if not j:
                    c.line(xx,xy[1](float(r['mean'])-1.96*float(r['SE'])),
                             xx,xy[1](float(r['mean'])+1.96*float(r['SE'])),INK,1.2)
                    c.dot(xx,xy[1](float(r['reading'])),COL[k],3.5,True)
    return note(c,639,'Thin lines show ±1.96 standard errors. A user is counted as silent when the instantaneous rate is below 10⁻⁷ bit/s/Hz.',
         'Users share a beamforming budget. High total throughput can coincide with a high probability of zero service.')


def distributions_by_user():
    v=data('per_user')
    tags=('Direct','Random','TwoStage','Alternating')
    c=head('Figure 7    |    The user rate distribution depends on the Rician factor',
           'Empirical cumulative probability    /    Six users per draw    /    1,000 draws for each satellite factor',641,tags)
    for i,db in enumerate((20,10)):
        y=bank('7',db,'users')
        z=[r for r in v if r['mapping']=='file' and int(r['db'])==db]
        title=f'Panel 7{"ab"[i]}    /    File convention    /    {db} dB'
        xt=ticks([x for k in tags for row in y[k]for x in row]+
                 [float(r['reading'])for r in z if r['reading']],2,True)
        xy=axis(c,76+566*i,199,470,295,title,xt,[0,.2,.4,.6,.8,1],'User rate  (bit/s/Hz)')
        for k in tags:
            vals=[max(0.,x)for row in y[k]for x in row]
            cdf_curve(c,xy,vals,COL[k],1)
            curve(c,xy,[(float(r['reading']),float(r['probability']))for r in z if r['scheme']==k],
                    COL[k],'paper',5)
    return note(c,641,'The captions interchange the two factors. The companion table gives both panel assignments on the same draws.',
          'Each CDF pools 6,000 observations, including zero rates. User averages use channel-level standard errors.')


def aperture():
    t=data('panels')
    z=[r for r in t if r['panel']=='9'and r['scheme']in PAPER]
    c=head('Figure 9    |    Two ways to index the surface',
           'Mean sum rate in bit/s/Hz    /    Six users    /    Independent horizontal axes    /    1,000 channels per new point',644)
    y=ticks((float(r[k])for k in ['paper','average']for r in z),4)
    for i,(title,label)in enumerate([('Published sweep','Number of elements  (thousands)'),
                               ('Recovered 20-cell model','Total element count')]):
        axisx=range(600,4201,600)if i else range(4,29,4)
        xy=axis(c,77+563*i,203,466,297,title,axisx,y,label)
        for k in PAPER:
            points=[(int(r['index'])*(600 if i else 4),float(r['average' if i else 'paper']))for r in z if r['scheme']==k]
            curve(c,xy,points,COL[k],'points'if i else 'dashed')
    return note(c,644,'Each recovered cell has 15 rows and 2 to 14 columns. Its amplitude scales from 1/28 to 7/28.',
            'The journal uses 4,000 to 28,000 elements per cell. A separate experiment uses this range and recalculates the cell centres.')



def changes():
    v=data('changes')
    h=756
    c=Canvas(1152,h,'What do longer iterations and curvature change?',
           'Average paired change in sum rate, bit/s/Hz    /    Each point represents one setting across its admitted channel draws.')
    groups=[(0,6,'4a'),(6,12,'4b'),(12,14,'7'),(14,23,'8a'),(23,31,'8b'),(31,38,'9')]
    rows=[('Alternating','AO20','AO 100 − AO 20',GREEN),
          ('Trust','TwoStage','Curvature − two-stage',ORANGE),
          ('Polished','Alternating','AO + joint − AO 100',PURPLE),
          ('Joint','Alternating','Joint − AO 100',BLUE)]
    span=26
    for start,end,label in groups:
        x=109+(start+end-1)*span/2
        c.label(x,105,'Fig. '+label,13,MUTED,'middle',True)
        if start:
            x=109+span*(start-.5)
            c.line(x,112,x,668,GREY,1,'4 4')
    for j,(a,b,title,color)in enumerate(rows):
        z=[r for r in v if r['first']==a and r['second']==b]
        assert len(z)==38
        y=151+j*141
        c.label(86,y-18,title,15,color,bold=True)
        hi=max(0.,max(float(r['high'])for r in z))
        lo=min(0.,min(float(r['low'])for r in z))
        def Y(v):return y+85*(hi-v)/(hi-lo)
        for r in [hi,lo]:
            c.label(77,Y(r)+5,f'{r:.3f}',13,MUTED,'end')
            c.line(90,Y(r),1089,Y(r))
        c.line(90,Y(0),1089,Y(0),MUTED,1.4)
        for r in z:
            x=109+span*int(r['setting'])
            mean=Y(float(r['difference']))
            c.line(x,Y(float(r['low'])),x,Y(float(r['high'])),color,1.6)
            c.dot(x,mean,color,3.6)
            c.line(x-3,Y(float(r['low'])),x+3,Y(float(r['low'])),color,1.2)
            c.line(x-3,Y(float(r['high'])),x+3,Y(float(r['high'])),color,1.2)
            if j==3:
                c.label(x,y+109,r['index'],11,MUTED,'middle')
    return note(c,h,'Bars are pointwise ±1.96 paired standard errors. Negative changes remain visible. Each row uses a different vertical scale.',
           'Within a group the labels are user count, dB for Fig. 7, exponent of two for Fig. 8 or archive position for Fig. 9.')


def make():
    y=[trajectories(),runtime(),sweeps('4'),distribution(),user_bars(),
       distributions_by_user(),sweeps('8'),aperture()]
    return {f'channel-figure-{i}':s for i,s in enumerate(y,2)}|{'channel-changes':changes()}


if __name__=='__main__':
    for title,svg in make().items():
        assert (ROOT/(title+'.svg')).read_bytes()==svg.encode('utf8'),title
        print(title,len(svg))

