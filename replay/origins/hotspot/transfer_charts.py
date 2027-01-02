"""Draw the change of units and layout from the paired instantaneous trials."""
from pathlib import Path
import csv
import json
from channel_charts import (Canvas, axis, curve, INK, GREY, MUTED, BG, GREEN, PURPLE, BLUE, ORANGE, GOLD,
        note, ticks, cdf_curve)

ROOT=Path(__file__).resolve().parent
LINES=('Direct','Random','AO20','Trust','Alternating','Joint','Normalized')
TINT=dict(zip(LINES,(BLUE,GOLD,'#783f75',ORANGE,GREEN,INK,'#117197')))
NAMES=dict(zip(LINES,('No RIS','Random','AO 20','Two-stage','AO 100','Joint','Rescaled TS')))


def read(name):
    with (ROOT/f'transfer-{name}.csv').open(encoding='utf-8',newline='')as f:
        return list(csv.DictReader(f))


def title(h,caption,sub,methods=LINES[:6],paper=True):
    c=Canvas(1152,h,caption,sub)
    x=34
    for k in methods:
        c.line(x,110,x+25,110,TINT[k],2.7)
        c.dot(x+12.5,110,TINT[k],3.4)
        c.label(x+34,115,NAMES[k],14,TINT[k],bold=True)
        x+=149
    if paper:
        c.dot(952,110,MUTED,5.6,True)
        c.label(969,115,'Paper reading',14,MUTED)
    return c


def arrays():
    t=read('rates')
    h=973
    c=title(h,'Changing the operating point    |    Users and Rician fading',
       '100 W    /    200 MHz    /    50 dB gain    /    3 dB protection    /    Mean sum rate in bit/s/Hz over 1,000 paired channels')
    labels=['4a     K = 10 dB','4b     K = 20 dB','8a     Six hotspot users','8b     One hotspot user']
    for j,p in enumerate(('4a','4b','8a','8b')):
        z=[r for r in t if r['panel']==p]
        x=sorted(set(int(r['x'])for r in z))
        y=ticks([float(r[k])for r in z for k in ('published','average')if r[k]],[4,4,5,2][j],True)
        lab='Number of users' if j<2 else 'Satellite Rician factor  (dB)'
        xy=axis(c,75+(j%2)*565,188+(j//2)*368,467,233,labels[j],x,y,lab)
        for a in LINES[:6]:
            w=[r for r in z if r['method']==a]
            curve(c,xy,[(int(r['x']),float(r['published']))for r in w if r['published']],TINT[a],'paper',6.5)
            curve(c,xy,[(int(r['x']),float(r['average']))for r in w],TINT[a],'points',3.2)
    return note(c,h,'The feed and protected terminals use recovered positions. Two or more hotspot users lie on a 10 m ring.',
                'The aperture has 25 cells of 28,000 elements. The joint optimizer is an additional control.')


def aperture():
    t=read('rates')
    h=679
    c=title(h,'Figure 9    |    Changing the aperture and user geometry',
           'Mean sum rate in bit/s/Hz    /    Six users    /    Satellite Rician factor 12 dB    /    1,000 draws at each size')
    y=ticks([float(r[k])for r in t if r['panel']in ('9','wide')for k in ('published','average')if r[k]],4)
    for i,(p,lab)in enumerate([('9','10 m ring and recovered feeds'),('wide','Recovered wide layout and feeds')]):
        z=[r for r in t if r['panel']==p]
        xy=axis(c,76+565*i,205,469,310,lab,range(4,29,4),y,'Elements per cell  (thousands)')
        for a in LINES[:6]:
            w=[r for r in z if r['method']==a]
            curve(c,xy,[(int(r['x'])/1000,float(r['published']))for r in w if r['published']],TINT[a],'paper',6.2)
            curve(c,xy,[(int(r['x'])/1000,float(r['average']))for r in w],TINT[a],'points',3.3)
    return note(c,h,'Every step changes the cell centres and the cascaded voltage gain. The paper readings appear only on the ring panel.',
               'The last ring point reuses the 12 dB draw bank from Figure 8a. The two panels share direct and reflected fading samples.')


def effects():
    t=read('paired')
    h=680
    c=Canvas(1152,h,'Changing one assumption at a time',
           'Mean paired differences in hotspot sum rate, bit/s/Hz    /    Whiskers are ±1.96 standard errors across channels.')
    pairs=[('wide','cluster','Wide − ring',BLUE),('scale','20 cells','Fixed 25 cells − saved 20 cells',ORANGE),
           ('wide','scale','Wide − fixed 25 cells',GREEN)]
    for j,(_,_,tag,col)in enumerate(pairs):
        x=[34,318,783][j]
        c.line(x,110,x+30,110,col,2.7)
        c.dot(x+15,110,col,3.4)
        c.label(x+39,115,tag,14,col,bold=True)
    for j,method in enumerate(('Trust','Alternating','Joint')):
        w=[r for r in t if r['comparison']==method and r['panel']=='9']
        assert len(w)==21
        s=[0.]+[float(r[k])for r in w for k in ('high','low')]
        step=next(x for x in [.25,.5,1,2,3,4,6,8]if max(s)-min(s)<=x*6)
        xy=axis(c,76+371*j,199,292,307,NAMES[method],range(1,8),ticks(s,step),'Sweep position',(.6,7.4))
        c.line(xy[0](.6),xy[1](0),xy[0](7.4),xy[1](0),MUTED,1.3,'4 3')
        for i,(a,b,_,col)in enumerate(pairs):
            v=[r for r in w if (r['a'],r['b'])==(a,b)]
            curve(c,xy,[(int(r['index'])+.14*(i-1),float(r['mean']))for r in v],col,'points',3.3)
            for r in v:
                x=xy[0](int(r['index'])+.14*(i-1))
                y,z=[xy[1](float(r[k]))for k in ('high','low')]
                c.line(x,y,x,z,col,1.6)
                for k in y,z:c.line(x-4,k,x+4,k,col,1.3)
    return note(c,h,'Blue isolates user positions. Orange and green each compare two sets of aperture and channel parameters at equal sweep rank.',
        'The tables give exact amplitudes and centres. The saved 20-cell index and the paper’s element count have different units.')


def rates():
    x=read('quantiles')
    y=read('users')
    v=json.loads((ROOT/'transferred/case-11.json').read_bytes())['raw']
    h=637
    c=title(h,'Figures 5 and 6    |    Who receives the gain?',
        'Six users on a 10 m ring    /    20 dB satellite Rician factor    /    1,000 draws    /    Empirical CDF and user averages')
    z=ticks([float(r['reading'])for r in x if r['reading']]+[a for k in LINES[:6]for a in v[k]],4)
    f=axis(c,74,198,469,293,'Hotspot sum rate    /    Cumulative probability',z,[0,.2,.4,.6,.8,1.],'Sum rate (bit/s/Hz)')
    r=ticks([float(r[k])for r in y for k in ('reading','estimate')if r[k]],1,True)
    g=axis(c,641,198,462,293,'Mean rate by user    /    bit/s/Hz',range(1,7),r,'Hotspot user',(.5,6.5))
    for i,k in enumerate(LINES[:6]):
        col=TINT[k]
        cdf_curve(c,f,v[k],col,1)
        curve(c,f,[(float(r['reading']),float(r['p']))for r in x if r['method']==k and r['reading']],col,'paper',5.8)
        for row in y:
            if row['method']!=k:continue
            a=g[0](int(row['user']))+10*(i-2.5)
            b=float(row['estimate']);d=1.96*float(row['SE'])
            c.line(a,g[1](0),a,g[1](b),col,8.)
            c.line(a,g[1](b-d),a,g[1](b+d),INK,1.3)
            if row['reading']:c.dot(a,g[1](float(row['reading'])),col,3.8,True)
    return note(c,h,'Figure 5 sums each draw before sorting. Figure 6 averages each user over all draws, including zero service.',
        'Whiskers show ±1.96 standard errors. User numbering follows the angular order on the new ring.')


def units():
    t=read('paired')
    p=[r for r in t if r['a']=='Normalized'and r['b']=='Trust'and(r['panel'],r['index'])!=('9','7')]
    assert len(p)==42
    h=600
    c=Canvas(1152,h,'How much does the scale of the first stage matter?',
        'Mean paired change in bit/s/Hz    /    Two-stage solution using 2× channel amplitudes in the first stage minus its unscaled counterpart')
    s=[0.]+[float(r[k])for r in p for k in ('high','low')]
    inc=next(z for z in (.001,.002,.005,.01,.025,.05,.1,.2,.3,.5,1.,1.5,2.,4.)if max(s)-min(s)<=7*z)
    y=ticks(s,inc)
    X=lambda i:108+24*i
    Y=lambda t:430-276*(t-y[0])/(y[-1]-y[0])
    for a in y:
        c.label(75,Y(a)+4,f'{a:g}',13,MUTED,'end')
        c.line(91,Y(a),1108,Y(a),MUTED if a==0. else GREY,1.4)
    ix=0
    for panel,lab in [('4a','10 dB'),('4b','20 dB'),('8a','Six users'),('8b','One user'),('9','Ring'),('wide','Wide')]:
        w=[r for r in p if r['panel']==panel]
        last=ix+len(w)
        c.label(X((ix+last-1)/2),121,lab,15,INK,'middle',True)
        if ix:c.line(X(ix-.5),133,X(ix-.5),474,GREY,1.25,'4 3')
        for j,r in enumerate(w,ix):
            x=X(j);m=float(r['mean'])
            col=GREEN if m>=0 else ORANGE
            a,b=Y(float(r['low'])),Y(float(r['high']))
            c.line(x,a,x,b,col,1.8)
            for y0 in [a,b]:c.line(x-4,y0,x+4,y0,col,1.3)
            c.dot(x,Y(m),col,3.5)
            n=int(r['index'])
            c.label(x,456,n*3 if panel.startswith('8')else n,12,MUTED,'middle')
        ix=last
    return note(c,h,'The second stage always uses the same physical channels and budgets. Each interval spans ±1.96 paired standard errors.',
        'Labels show users, dB, then aperture position. Ring position 7 is the same input as six users at 12 dB.')


def make():
    return {'transfer-'+name:f()for name,f in [('sweeps',arrays),('aperture',aperture),
        ('distribution',rates),('effects',effects),('units',units)]}


if __name__=='__main__':
    for k,s in make().items():
        assert (ROOT/(k+'.svg')).read_bytes()==s.encode('utf8'),k
        print(k,len(s))
