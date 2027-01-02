"""Standalone simulation figures. No loaded images or digitized paper values."""
import math
from itertools import groupby
from plots import Canvas,axis,INK,MUTED,GREY,BLUE,GOLD,GREEN,ORANGE,PURPLE
from corrected_rows import (read,write_table,STRATEGIES,STAT,tables,FOLDER,check)

LABEL=dict(zip(STRATEGIES,('No RIS','Random','AO 20','Two-stage','AO 100','Joint')))
COL=dict(zip(STRATEGIES,(BLUE,'#956700',PURPLE,ORANGE,GREEN,INK)))
DASH=dict(zip(STRATEGIES,('8 4','2 3','8 3 2 3','none','none','4 3')))
ALIAS={'NoRIS':'Direct','TwoStage':'Trust','AO':'Alternating'}
for k,v in ALIAS.items():
    LABEL[k]=LABEL[v] if k!='AO'else 'Alternating'
    COL[k]=COL[v]
    DASH[k]=DASH[v]
SANS='bit/s/Hz'
BASE='100 W    /    200 MHz    /    25 cells    /    +3 dB protected SINR'
PROB=[0,.2,.4,.6,.8,1.]


def top(h,title,sub,keys=STRATEGIES,labels=LABEL):
    c=Canvas(1152,h,title,sub)
    for i,k in enumerate(keys):
        x=34+176*i
        c.line(x,111,x+36,111,COL[k],2.6,DASH[k])
        c.dot(x+18,111,COL[k],3.3,DASH[k]!='none')
        c.label(x+45,116,labels[k],15,COL[k],bold=True)
    return c


def footer(c,h,txt,txt2):
    c.line(32,h-71,1120,h-71)
    c.label(32,h-44,txt,15,INK)
    c.label(32,h-21,txt2,14,MUTED)
    return c.finish()


def scale(y,zero=True,limit=6):
    lo=min(y);hi=max(y)
    if zero:lo=min(0.,lo);hi=max(0.,hi)
    span=max(hi-lo,1.e-7)
    z=10.**math.floor(math.log10(span/limit))
    step=next(t*z for t in [1,1.5,2,2.5,3,4,5,6,8,10] if t*z*limit>=span)
    i=math.floor(lo/step);j=math.ceil(hi/step)
    if i==j:j+=1
    return [round(t*step,10) for t in range(i,j+1)]


def whisker(c,x,y0,y1,col,arm=3.5):
    c.line(x,y0,x,y1,col,1.5)
    for t in (y0,y1):c.line(x-arm,t,x+arm,t,col,1.4)


def series(c,xy,k,data,skip=1,se=False,shift=0.,shade=None):
    X,Y=xy;prev=None
    col=shade or COL[k]
    for j,q in enumerate(data):
        if q[1] is None:
            prev=None
            continue
        x,y=X(q[0])+shift,Y(q[1])
        if prev:c.line(*prev,x,y,col,2.45,DASH[k])
        if se:whisker(c,x,Y(q[1]+1.96*q[2]),Y(q[1]-1.96*q[2]),col)
        if j%skip==0:c.dot(x,y,col,3.65,DASH[k]!='none')
        prev=(x,y)


def bounds(rows,key='mean',se='se'):
    return [r[key]+s*1.96*(r[se]or 0.) for r in rows if r[key]is not None for s in [-1,1]]


def iterations(r):
    h=635;tr=read('duration.json')['trials'][-1]
    keys=['Direct','Random','Alternating','Joint']
    c=top(h,'02    |    What happens after twenty updates?',
         'Six hotspot users    /    Satellite Rician factor 20 dB    /    1,000 paired draws    /    Mean sum rate in bit/s/Hz',keys,
         dict(LABEL,Alternating='Alternating'))
    for i,(lo,ks,tit)in enumerate([(0,keys,'From initialization'),(20,keys[2:],'Late iterations')]):
        s=[a for a in r if a['step']>=lo and a['method']in ks]
        xs=range(lo,121,20)
        ys=scale([a['mean']for a in s],not i)
        xy=axis(c,78+566*i,190,459,285,tit,xs,ys,'Step within each method')
        for k in ks:
            series(c,xy,k,[(a['step'],a['mean'])for a in s if a['method']==k],10)
    return footer(c,h,'A step is an alternating cycle, a joint update or a power update. Its cost depends on the method.',
        f"At step 120, {tr['stops120']:,} of 1,000 alternating runs meet both residual tests. The mean still includes every run.")


def timing(r):
    h=657
    c=Canvas(1152,h,'03    |    Process time per simulated channel',
        'Satellite Rician factor 20 dB    /    One host    /    Three paired batches of 1,000 draws    /    Lower is faster')
    for j,t in enumerate(('Total CPU time','Surface CPU time','Total elapsed time')):
        col=[GREEN,ORANGE,BLUE][j];x=34+301*j
        c.line(x,111,x+30,111,col,2.6)
        c.dot(x+15,111,col,3.5)
        c.label(x+40,116,t,15,col,bold=True)
    y=scale([a['maximum']for a in r])
    for j,(k,title)in enumerate([('Trust','Two-stage    /    ms per channel'),('Alternating','AO 100    /    ms per channel')]):
        xy=axis(c,76+565*j,193,461,290,title,range(1,7),y,'Number of hotspot users')
        for i,component in enumerate(('total','phase','elapsed')):
            col=[GREEN,ORANGE,BLUE][i]
            v=[a for a in r if a['method']==k and a['component']==component]
            check([a['users']for a in v]==list(range(1,7)),'timing order')
            prev=None
            for q in v:
                x=xy[0](q['users'])+(i-1)*6
                z=xy[1](q['mean'])
                whisker(c,x,xy[1](q['minimum']),xy[1](q['maximum']),col)
                if prev:c.line(*prev,x,z,col,2.2)
                c.dot(x,z,col,3.45)
                prev=(x,z)
    return footer(c,h,'Markers show the average. Whiskers span the three measurements. Surface time is part of total CPU time.',
        'Intel Core i7-10700   /   Python   /   Vectorized batches after channel admission. Batch times measure throughput.')


def abscissa(p,x):
    return x/1000 if p=='9'else x


def sweeps(fig,rows,pairs):
    panels={4:[('4a','10 dB'),('4b','20 dB')],8:[('8a','Six users'),('8b','One user')],
            9:[('9','Six users    /    Satellite Rician factor 12 dB')]}[fig]
    xlabel={4:'Hotspot users',8:'Satellite Rician factor (dB)',9:'Elements per cell (thousands)'}[fig]
    t={4:'04    |    Sharing the hotspot',8:'08    |    Changing the line-of-sight strength',
       9:'09    |    Reflecting elements in each cell'}[fig]
    h=987
    c=top(h,t,BASE+'    /    1,000 draws per point')
    for i,(title,k,col,dash)in enumerate([('AO 100 minus two-stage','Alternating',GREEN,'none'),
            ('AO 100 minus AO 20','AO20',PURPLE,DASH['AO20']),('Joint minus AO 100','Joint',INK,DASH['Joint'])]):
        x=35+358*i
        c.line(x,555,x+31,555,col,2.6,dash);c.dot(x+15,555,col,3.3,dash!='none')
        c.label(x+41,560,title,15,col,bold=True)
    for j,(p,caption)in enumerate(panels):
        first=[a for a in rows if a['panel']==p]
        second=[a for a in pairs if a['panel']==p]
        x=sorted({int(abscissa(p,a['x']))for a in first})
        left=78+565*j;w=459 if len(panels)==2 else 1020
        unit=1 if fig==4 else (3 if fig==8 else 4)
        span=(x[0]-.16*unit,x[-1]+.16*unit)
        y=scale(bounds(first))
        xy=axis(c,left,187,w,253,caption+'    /    Sum rate (bit/s/Hz)',x,y,xlabel,span)
        for k in STRATEGIES:
            data=[(abscissa(p,a['x']),a['mean'],a['se'])for a in first if a['method']==k]
            series(c,xy,k,data,se=True)
        y=scale(bounds(second,'change'))
        xy=axis(c,left,629,w,206,'Paired difference (bit/s/Hz)',x,y,xlabel,span)
        c.line(left,xy[1](0),left+w,xy[1](0),MUTED,1.3,'4 3')
        for n,(k,a,b)in enumerate([('Alternating','Alternating','Trust'),('AO20','Alternating','AO20'),
                                 ('Joint','Joint','Alternating')]):
            pts=[(abscissa(p,v['x']),v['change'],v['se'])for v in second if (v['method'],v['base'])==(a,b)]
            check([z[0]for z in pts]==x,'sweep order')
            series(c,xy,k,pts,se=True,shift=(n-1)*4)
    txt={4:'Each layout has 16 receivers in all. Adding a hotspot user also changes the protected set.',
         8:'Both panels use decimal dB settings. The six-user sweep includes 24 dB. The single-user sweep ends at 21 dB.',
         9:'Each cell grows from 4,000 to 28,000 elements. The model uses ideal gain and one phase per cell, without hardware losses.'}[fig]
    return footer(c,h,txt,'Whiskers span ±1.96 standard errors. Differences use the same channel draw. Small horizontal offsets separate the whiskers.')


def cdf(c,xy,k,values,xrange):
    # Round after mapping to pixels. Combine consecutive horizontal and
    # vertical steps only if they land on the same 0.1-pixel coordinate.
    X,Y=xy
    xs=sorted(round(X(x),1)for x in values)
    pts=[(round(X(xrange[0]),1),round(Y(0),1))]
    n=0
    for x,g in groupby(xs):
        n+=sum(1 for _ in g)
        y=round(Y(n/len(xs)),1)
        if y==pts[-1][1]:continue
        pts.append((x,y))
    check(n==len(xs) and pts[-1][1]==round(Y(1),1),'ECDF endpoints')
    path='M%g %g'%pts[0]+''.join('H%gV%g'%p for p in pts[1:])+'H%.1f'%X(xrange[-1])
    c.out.append(f'<path d="{path}" stroke="{COL[k]}" stroke-width="2.3" fill="none" stroke-dasharray="{DASH[k]}"/>')


def curves(data,individual):
    h=645
    if individual:
        heading='07    |    Rate of a single hotspot user'
        sub='Empirical cumulative probability    /    Six users per draw    /    Pool of 6,000 rates for each method and factor'
    else:
        heading='05    |    Total rate across six hotspot users'
        sub='Empirical cumulative probability    /    Satellite Rician factor 20 dB    /    One total for each of 1,000 draws'
    c=top(h,heading,sub)
    for j,(label,values)in enumerate(data.items()):
        l=79+565*j
        title='Satellite Rician factor '+label if individual else 'Cumulative probability'
        x=scale([v for vs in values.values()for v in vs],individual,7)
        xy=axis(c,l,190,460 if individual else 1018,286,title,x,PROB,
          'User rate (bit/s/Hz)'if individual else 'Sum rate (bit/s/Hz)')
        for k in STRATEGIES:cdf(c,xy,k,values[k],x)
    if individual:
        return footer(c,h,'Zero service contributes to each empirical jump at the origin. Within a draw the six rates are dependent.',
            'Panels are labeled by the generated Rician factor. The CSV gives inverse empirical quantiles and the sample minimum.')
    return footer(c,h,'The six rates are summed within a draw before sorting. The resulting distribution includes low-rate channels.',
         'Step curves use all draws. The CSV reports inverse empirical quantiles at each percentage point.')


def bars(r):
    h=642
    c=top(h,'06    |    Who receives the rate?',
        'Six users    /    Satellite Rician factor 20 dB    /    1,000 paired channels    /    Users numbered in angular order')
    for j,title in enumerate(['Mean user rate (bit/s/Hz)','Share of draws below 0.0000001 bit/s/Hz']):
        xy=axis(c,76+565*j,190,462,287,title,range(1,7),PROB if j else scale(bounds(r)),
                 'Hotspot user',(.5,6.5))
        for i,k in enumerate(STRATEGIES):
            for q in r:
                if q['method']!=k:continue
                xx=xy[0](q['user'])+10*(i-2.5)
                a=q['silent_share']if j else q['mean']
                c.line(xx,xy[1](0),xx,xy[1](a),COL[k],8.7)
                if not j:whisker(c,xx,xy[1](a-1.96*q['se']),xy[1](a+1.96*q['se']),INK,3)
    return footer(c,h,'Means include inactive users on every draw. Whiskers span ±1.96 standard errors across complete channels.',
        'A high sum rate can coincide with occasional zero service. The right panel measures the frequency for each user.')


def shared(rows):
    h=1315
    val=[a for a in rows if a['profile']=='common']
    top_requested=[a for a in rows if a['profile']=='requested']
    common=10*math.log10(val[0]['target'])
    feasible=sum(bool(q['feasible'])for q in top_requested if q['method']=='AO')
    sub=f'100 W    /    25 cells    /    Ground factor 0 dB    /    +3 dB feasible for {feasible} of 18 simultaneous-service settings'
    c=top(h,'10    |    What fixed beams can deliver with statistical CSI',sub,STAT)
    c.line(672,111,718,111,ORANGE,1.7,'6 3')
    c.label(729,116,'+3 dB request',15,ORANGE,bold=True)
    c.line(900,111,946,111,BLUE,1.7,'3 3')
    c.label(957,116,'Shared target',15,BLUE,bold=True)
    y=scale([10*math.log10(a['upper'])for a in val]+[3.,common])
    sy=scale(bounds(val,'mc')+[a['moment']for a in val])
    for i,d in enumerate([0,10,20]):
        left=72+369*i
        x=[a for a in val if a['rician_db']==d]
        z=[a for a in x if a['method']=='AO']
        xy=axis(c,left,188,287,161,f'{d} dB    /    SINR ceiling (dB)',range(1,7),y,'Hotspot users',(.8,6.2))
        for c0,target,dash in [(ORANGE,3.,'6 3'),(BLUE,common,'3 3')]:
            c.line(left,xy[1](target),left+287,xy[1](target),c0,1.7,dash)
        series(c,xy,'AO',[(a['users'],10*math.log10(a['upper']))for a in z],shade=INK)
        for tkey,y0,tit in [('mc',534,'Mean over 1,000 channels'),('moment',848,'Moment approximation')]:
            xy=axis(c,left,y0,287,173,f'{d} dB    /    {tit}',range(1,7),sy,'Hotspot users',(.8,6.2))
            for k in STAT:
                data=[(a['users'],a[tkey],a['se'])for a in x if a['method']==k]
                series(c,xy,k,data,se=tkey=='mc')
    c.line(32,433,1120,433)
    c.label(32,465,f'Rate at a common protected SINR target of {common:.3f} dB    /    bit/s/Hz',19,INK,bold=True)
    c.line(32,1093,1120,1093)
    shown=[q for q in top_requested if q['feasible']]
    check(feasible==1 and len(shown)==3 and all((q['rician_db'],q['users'])==(20,6)for q in shown),'only simultaneous setting')
    c.label(32,1127,'Original +3 dB target    /    20 dB satellite factor    /    10 protected users, 6 hotspot candidates',18,INK,bold=True)
    for j,k in enumerate(STAT):
        [v]=[q for q in shown if q['method']==k]
        c.label(32+368*j,1165,LABEL[k],16,COL[k],bold=True)
        c.label(32+368*j,1194,f"Mean rate {v['mc']:.3f}   ±   {1.96*v['se']:.3f} bit/s/Hz",15,INK)
        c.label(32+368*j,1220,f"Max observed miss frequency (1,000 draws) {v['peak_outage']:.1%}",14,MUTED)
    return footer(c,h,'The target applies to protected users. Hotspot users have no rate floor. A positive sum can serve a single hotspot user.',
        'Each vertical interval or ± range is 1.96 Monte Carlo standard errors on the mean. Infeasible cases have no assigned rate.')


def make():
    v,x5,x7,pair,ip=tables()
    figures={2:iterations(v[2]),3:timing(v[3]),4:sweeps(4,v[4],ip),5:curves(x5,False),
             6:bars(v[6]),7:curves(x7,True),8:sweeps(8,v[8],ip),9:sweeps(9,v[9],ip),10:shared(v[10])}
    data={f'fig{k:02}.csv':write_table(a)for k,a in v.items()}
    data.update({f'fig{k:02}.svg':a for k,a in figures.items()})
    data['instant-pairs.csv']=write_table(ip)
    data['statistical-pairs.csv']=write_table(pair)
    return data


if __name__=='__main__':
    for name,s in make().items():
        check((FOLDER/name).read_bytes()==s.encode('utf8'),name)
        print(name,len(s))

