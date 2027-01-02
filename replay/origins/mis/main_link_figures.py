"""Five plots using only computed SNR rows in the recovered coordinate system."""
import io
from chartformat import (Canvas,axis,curve,key,line,need,ticks,csv,math,np,ramp,COOL,rectangle,
                   GREEN,ORANGE,BLUE,GOLD,PURPLE,INK,MUTED,GREY,HERE,legend)
from main_communication import tables

TINT=[GREEN,ORANGE,BLUE,PURPLE,INK]


def rows(table):
    return list(csv.DictReader(io.StringIO(table)))


def finish(c,h,a,b):
    c.line(32,h-74,1126,h-74)
    c.label(32,h-46,a,15,INK)
    c.label(32,h-21,b,14,MUTED)
    return c.finish()


def pattern(data,n,control=False):
    h=662
    dims=(1,2)if control else ((2,1)if n==7 else (2,2))
    need(all((int(v['m_rows']),int(v['m_cols']))==dims for v in data),'panel geometry')
    title='07   |   Axis control' if control else '0%d   |   Four user directions'%n
    c=Canvas(1160,h,title+' on a %d × %d surface'%dims,
        'Signal-to-noise ratio in linear units    /    Polar angle 45°    /    Half-wavelength pitch    /    1 × 1 sliding layer')
    labels=[f'Offset ({i}, {j})'for i in range(dims[0])for j in range(dims[1])]
    legend(c,labels,x=32,step=181,colors=TINT)
    key(c,32+181*len(labels),110,'Stationary',INK,'7 5',False)
    xx=[float(a['azimuth_deg'])for a in data]
    yy=ticks([float(a[k])for a in data for k in ('maximum','static')])
    xy=axis(c,92,190,1018,305,'Received SNR',range(-90,91,15),yy,'Azimuth (degrees)')
    targets=[r for r in data if r['target']=='True']
    for r in targets:
        x=xy[0](float(r['azimuth_deg']))
        c.line(x,xy[1](0),x,xy[1](yy[-1]),MUTED,1.45,'3 4')
    for i,k in enumerate([f'position_{j+1}'for j in range(len(labels))]+['static']):
        vals=[float(q[k])for q in data]
        col=INK if k=='static'else TINT[i]
        line(c,xy,xx,vals,col,2.5,k!='static')
    for r in targets:
        x=xy[0](float(r['azimuth_deg']))
        y=xy[1](float(r['maximum']))
        c.dot(x,y,INK,6.,True)
        c.dot(x,y,INK,2.)
    u=min(float(r['maximum'])for r in targets)
    v=min(float(r['static'])for r in targets)
    return finish(c,h,f'Rings mark the selected SNR at the four exact azimuths. Minimum SNR is {u:.6f} with motion and {v:.6f} when stationary.',
        'Each offset is a row and column displacement from the upper left cell. All offsets use the same pair of phase profiles.')


def heat(data):
    h=1664
    c=Canvas(1510,h,'09    |    How much does translation improve the weakest link?',
        'Minimum scheduled SNR divided by the best stationary SNR found on the same first layer    /    600 configurations')
    low=1.;top=math.ceil(10*max(float(r['ratio'])for r in data))/10.
    need(top>1. and min(float(r['ratio'])for r in data)>=1.-1.e-7,'nonnegative improvement')
    for i in range(300):
        rectangle(c,42+i*2.,103,2.2,18,ramp(COOL,i/299))
    c.label(42,144,'1.00×',14,MUTED)
    c.label(642,144,f'{top:.2f}×',14,MUTED,'end')
    c.label(733,116,'Columns and rows count cells in the second layer.',16,INK,bold=True)
    c.label(733,143,'Each corner mark indicates a gain above the stationary upper bound in both runs.',15,MUTED)
    for j,k in enumerate([8,16,32]):
        for i,d in enumerate([6,8,10]):
            w=386;side=w/d
            x=77+i*496;y=214+j*479
            c.label(x,y-37,f'{d} × {d} fixed aperture    /    {k} users',17,INK,bold=True)
            for a in range(1,d+1):
                c.label(x+(a-.5)*side,y-10,a,14,MUTED,'middle')
                c.label(x-16,y+(d-a+.5)*side+4,a,14,MUTED,'end')
            z=[r for r in data if (int(r['K']),int(r['m_rows']))==(k,d)]
            need(len(z)==d*d and len({(r['n_rows'],r['n_cols'])for r in z})==d*d,'heat coverage')
            for q in z:
                a,b=int(q['n_rows']),int(q['n_cols'])
                left=x+(b-1)*side
                t=y+(d-a)*side
                v=float(q['ratio']);yfrac=(v-low)/(top-low)
                fill=ramp(COOL,yfrac)
                rectangle(c,left,t,side-.9,side-.9,fill)
                light=sum(c0*((int(fill[h:h+2],16)/255+.055)/1.055)**2.4
                          for c0,h in zip((.2126,.7152,.0722),(1,3,5)))
                fg='white' if light<.179 else '#000000'
                c.label(left+side/2-.2,t+side/2+4.5,f'{v:.2f}',14 if d<10 else 12.5,fg,'middle',True)
                if q['both_above_bound']=='True':rectangle(c,left+2,t+2,5.,5.,fg)
    c.label(32,h-29,'Rows increase upwards. At equal layer dimensions only one offset remains and the stationary solution is feasible on both layers.',15,MUTED)
    return c.finish()


def series_key(c,x,y,text,color,dashed=False):
    c.line(x,y,x+27,y,color,2.6,'6 4' if dashed else 'none')
    c.dot(x+13,y,color,3.7,dashed)
    c.label(x+36,y+5,text,14,color,bold=True)


def splits(data):
    h=1185
    c=Canvas(1240,h,'10    |    Dividing a fixed element budget between layers',
        'Minimum SNR in linear units    /    One common phase profile per layer    /    Worst user after discrete offset selection')
    series_key(c,34,111,'Row allocation',GREEN)
    series_key(c,260,111,'Column allocation',ORANGE,True)
    key(c,538,111,'Single square surface',BLUE,'7 5',False)
    key(c,849,111,'Stationary upper bound',INK,'4 3',False)
    for j,k in enumerate((8,16,32)):
        for i,d in enumerate((8,10,12)):
            z=[r for r in data if int(r['elements'])==d*d and int(r['K'])==k]
            u=sorted({int(r['mobile'])for r in z})
            need(len(u)*2==len(z)==d+2,'all splits')
            y=ticks([float(t[v])for t in z for v in ['linear_snr','square_ceiling']])
            xy=axis(c,76+406*i,194+316*j,320,193,f'{d*d} cells    /    {k} users',u,y,'Sliding cells')
            for q,k0,ds in [('square_control',BLUE,'7 5'),('square_ceiling',INK,'4 3')]:
                y0=xy[1](float(z[0][q]))
                c.line(xy[0](min(u)),y0,xy[0](max(u)),y0,k0,1.8,ds)
            for n,col in enumerate([GREEN,ORANGE],1):
                pts=[(int(q['mobile']),float(q['linear_snr']))for q in z if q['split']==str(n)]
                need([s for s,t in pts]==u,'abscissas')
                curve(c,xy,pts,col,'points' if n==1 else 'dashed',3.7)
    return finish(c,h,'Row allocation grows the second layer by two rows per step. The other allocation transposes both rectangles.',
          'The dashed controls use the entire element budget on a single square. At the right endpoint both layers fully overlap.')


def users(data):
    h=720
    c=Canvas(1160,h,'11    |    Serving more directions with the same first layer',
           'Minimum SNR in linear units    /    64 first-layer elements    /    All physically distinct shifts are available')
    for j,text in enumerate(['36 sliding cells','16 sliding cells','4 sliding cells','Stationary']):
        series_key(c,32+204*j,110,text,(TINT[:3]+[INK])[j],j%2==1)
    key(c,869,110,'Per-user steering limit',MUTED,'6 4',False)
    for i,title in enumerate(['1 × 64 first layer','8 × 8 first layer']):
        z=[q for q in data if int(q['m_rows'])==[1,8][i]]
        xy=axis(c,79+i*568,191,462,371,title,range(2,17,2),range(0,46,5),'Number of users')
        y=xy[1](40.96)
        c.line(xy[0](2),y,xy[0](16),y,MUTED,1.5,'6 4')
        for s,colour in enumerate(TINT[:3]+[INK]):
            n=[36,16,4,4][s]
            v=[q for q in z if int(q['mobile'])==n]
            vals=[(int(q['K']),float(q['stationary'if s==3 else 'linear_snr']))for q in v]
            need([q[0]for q in vals]==list(range(2,17,2)),'all user counts')
            curve(c,xy,vals,colour,'points'if s%2==0 else 'dashed',5.-.65*s)
    return finish(c,h,'With 36 sliding cells, the line has 29 shifts and the square has nine. For one or two distinct rays the optimum is computed exactly.',
             'The 40.96 ceiling allows a distinct coherent phase profile per user. All plotted designs use the same profiles across users.')


def make(root=HERE,*,patterns_only=False):
    data=tables(root,patterns_only=patterns_only)
    for f in range(7,9 if patterns_only else 12):
        t=f'comm-{f:02}'
        a=rows(data[t+'.csv'])
        data[t+'.svg']=pattern(a,f)if f<=8 else {9:heat,10:splits,11:users}[f](a)
    data['comm-07-axis.svg']=pattern(rows(data['comm-07-axis.csv']),7,True)
    return data


if __name__=='__main__':
    for name,v in make().items():
        if name.endswith('.svg'):
            need((HERE/'figures'/name).read_bytes()==v.encode('utf8'),name)
            print(name,len(v))
