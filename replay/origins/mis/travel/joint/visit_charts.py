"""Travel-aware comparisons for the three geometry sweeps.

Render only from plot-entry records. The discrete colour bins and the
strict comparison margin use the same linear-domain convention as the CSV.
"""
from pathlib import Path
import math
import csv
from all_lengths import HOME,EPS,need
from chartformat import (Canvas,rectangle,key,line,INK,GREY,MUTED,GREEN,ORANGE,
                         BLUE,GOLD,PURPLE)

HAZE='#f0f5f8'
DARK='#21375f'
FRONT=('#f8c39d','#d6eddf','#96d2bd','#49aa9d','#197b80','#113b5e')
BOUNDS=(1,1.15,1.35,1.6,2.0)


def measure(c,x,y,value,anchor='middle',color=MUTED):
    c.label(x,y,value,14,color,anchor)


def origin(c,x,y,w,h,xticks,yticks,start=None,end=None):
    lo=xticks[0] if start is None else start
    hi=xticks[-1] if end is None else end
    def X(i):
        return x+(i-lo)*w/(hi-lo)
    def Y(v):
        return y+h-(v-yticks[0])*h/(yticks[-1]-yticks[0])
    for q in yticks:
        c.line(x,Y(q),x+w,Y(q),GREY,1.)
        measure(c,x-12,Y(q)+5,'%g'%q,'end')
    for a in xticks:
        measure(c,X(a),y+h+23,'%g'%a)
    return X,Y


def show(c,x,y,entries,space):
    for j,(name,color,dash) in enumerate(entries):
        key(c,x+space*j,y,name,color,dash,dash=='none')


def map_design(points):
    c=Canvas(1170,1134,'One round trip   /   Can motion beat a stationary surface?',
             'Figure 9   •   Weakest-user SNR divided by the upper bound for the stationary first layer. The same phase pair serves all users.')
    labels=['Not above','Up to 1.15','1.15 to 1.35','1.35 to 1.60','1.60 to 2','Above 2']
    for j,(t,col) in enumerate(zip(labels,FRONT)):
        x=45+183*j
        rectangle(c,x,100,22,15,col)
        c.label(x+31,113,t,15)
    c.label(45,146,'Slider columns increase to the right and rows increase upward. The empty corner has no travel. Classes use unrounded linear SNR.',14,MUTED)
    for j,k in enumerate((8,16,32)):
        c.label(219+375*j,187,'%d users'%k,19,INK,'middle',True)
    for i,m in enumerate((6,8,10)):
        for j,k in enumerate((8,16,32)):
            a=sorted((z for z in points if z['figure']==9 and z['first_cells']==m*m and z['users']==k),
                     key=lambda z:z['point'])
            need(len(a)==m*m-1,'complete aperture grid')
            u=106+375*j
            top=216+299*i
            d=226/m
            for w in a:
                r,s=map(int,w['code'].split('-')[1].split('x'))
                ratio=w['joint_1']/w['comparator_upper']
                scale=0 if w['joint_1']<=w['comparator_upper']+EPS else sum(ratio>v for v in BOUNDS)
                rectangle(c,u+d*(s-1),top+d*(m-r),d-1,d-1,FRONT[scale])
            for q in range(m):
                measure(c,u+d*(q+.5),top+245,q+1)
                measure(c,u-10,top+d*(m-q-.5)+5,q+1,'end')
            number=sum(z['joint_1']>z['comparator_upper']+EPS for z in a)
            c.label(u+113,top+271,'%d × %d first layer    /    %d of %d above'%(m,m,number,len(a)),15,INK,'middle',True)
    c.label(585,1118,'The bound applies to a stationary design with the same first layer. The slider adds hardware.',14,MUTED,'middle')
    return c.finish()


def splits(points):
    c=Canvas(1270,1068,'Equal element budgets   /   How much can one trip recover?',
             'Figure 10   •   Linear weakest-user SNR divided by the stationary upper bound at the same total cell count. Above 1 beats the bound.')
    show(c,43,109,[('Locked phases, 1 trip',ORANGE,'none'),('Joint, 1 trip',GREEN,'none'),
                   ('Joint, 4 trips',BLUE,'none'),('Stationary design',GOLD,'7 5'),
                   ('Stationary bound',INK,'7 5')],244)
    for row,n in enumerate((64,100,144)):
        for j,k in enumerate((8,16,32)):
            a=sorted((z for z in points if z['figure']==10 and z['first_cells']+z['second_cells']==n
                        and z['users']==k),key=lambda z:z['point'])
            x=78+409*j
            top=191+259*row
            count=len(a)
            need(count==6+2*row and len(set(v['comparator_upper']for v in a))==1,'equal reference')
            c.label(x,top-21,'%d cells    /    %d users'%(n,k),17,INK,'start',True)
            axis=origin(c,x,top,334,176,range(1,count+1),(0,.5,1,1.5),.5,count+.5)
            for key0,col in [('comparator',GOLD),('comparator_upper',INK)]:
                y=axis[1](a[0][key0]/a[0]['comparator_upper'])
                c.line(x,y,x+334,y,col,1.8,'7 5')
            for idx,z in enumerate(a,1):
                X,Y=axis
                f=z['comparator_upper']
                left=X(idx)-8
                right=X(idx)+8
                c.line(left,Y(z['locked_1']/f),X(idx),Y(z['joint_1']/f),GREY,2.)
                c.line(X(idx),Y(z['joint_1']/f),right,Y(z['joint_4']/f),GREY,2.)
                for u,tag,col in ((left,'locked_1',ORANGE),(X(idx),'joint_1',GREEN),(right,'joint_4',BLUE)):
                    c.dot(u,Y(z[tag]/f),col,3)
    c.line(40,951,1230,951)
    c.label(42,977,'Split index',15,INK,bold=True)
    c.label(160,977,'Odd indices use the shapes below. Even indices transpose both shapes. Each comparison uses the same number of elements.',14,MUTED)
    for i,(n,pairs)in enumerate([(64,'1 · 8×7 + 2×4   |   3 · 8×6 + 4×4   |   5 · 8×5 + 6×4'),
                   (100,'1 · 10×9 + 2×5   |   3 · 10×8 + 4×5   |   5 · 10×7 + 6×5   |   7 · 10×6 + 8×5'),
                   (144,'1 · 12×11 + 2×6   |   3 · 12×10 + 4×6   |   5 · 12×9 + 6×6   |   7 · 12×8 + 8×6   |   9 · 12×7 + 10×6')]):
        c.label(42,1000+23*i,str(n)+' cells',14,BLUE,bold=True)
        c.label(160,1000+23*i,pairs,15)
    return c.finish()


def users(points):
    c=Canvas(1260,824,'Serving more users   /   Joint phase and route design',
             'Figure 11   •   Minimum linear SNR across users. The stationary reference uses the same 64-cell first layer in each panel.')
    show(c,47,112,[('Locked phases, 1 trip',ORANGE,'none'),('Joint, 1 trip',GREEN,'none'),
                 ('Joint, 4 trips',BLUE,'7 5'),('Stationary bound',GOLD,'7 5')],294)
    for i,base in enumerate(('1x64','8x8')):
        for j,n in enumerate((36,16,4)):
            a=sorted([z for z in points if z['figure']==11 and z['second_cells']==n and
                      z['code'].split('-')[0]==base],key=lambda z:z['users'])
            k=[z['users']for z in a]
            need(k==list(range(2,17,2)),'ordered user counts')
            tag=a[0]['code'].rsplit('-',1)[0].replace('x','×').replace('-',' + ')
            x=68+j*408
            top=194+289*i
            c.label(x,top-21,tag,17,INK,'start',True)
            axes=origin(c,x,top,342,199,k,(0,10,20,30,40,45),1.7,16.3)
            X,Y=axes
            for metric,color,solid in [('locked_1',ORANGE,True),('joint_1',GREEN,True),
                                       ('joint_4',BLUE,False),('comparator_upper',GOLD,False)]:
                r=[z[metric]for z in a]
                need(max(r)<45,'user sweep plot range')
                line(c,axes,k,r,color,2.4,solid)
                if solid:
                    for u,v in zip(k,r):
                        c.dot(X(u),Y(v),color,3.)
    c.label(630,754,'Users in increasing azimuth order',16,INK,'middle',True)
    c.label(630,791,'The two joint designs can coincide. Each path includes the return to the origin.',15,MUTED,'middle')
    return c.finish()


def plot_rows(points,distances):
    by_trip={}
    for group in (9,10,11):
        cases=[r for r in distances if r['figure']==group]
        for field in ('main_95_old','menu_95_old','menu_95_best','menu_100_best'):
            values=[r[field]/r['trip']for r in cases]
            need(min(values)>=0.,'reachable reference')
            by_trip[group,field]=sorted(values)
    return by_trip


def fractions(points,distances):
    values=plot_rows(points,distances)
    c=Canvas(1260,610,'How far does the slider have to travel?',
             'Share of settings reaching a fraction of the best free-motion SNR. For each setting, one phase pair is chosen before departure.')
    show(c,43,109,[('Main, 95% of original',ORANGE,'none'),('Menu, 95% of original',GREEN,'none'),
                 ('Menu, 95% of menu best',BLUE,'7 5'),('Menu, 100% of menu best',PURPLE,'7 5')],295)
    for j,(fig,name) in enumerate([(9,'Slider shapes'),(10,'Equal cell counts'),(11,'Users')]):
        x=73+406*j
        y=202
        a=values[fig,'main_95_old']
        c.label(x,y-26,'%s    /    %d entries'%(name,len(a)),17,INK,'start',True)
        X,Y=origin(c,x,y,334,238,(0,1,2,3,4,5),(0,20,40,60,80,100))
        for field,color,solid in [('main_95_old',ORANGE,True),('menu_95_old',GREEN,True),
                                  ('menu_95_best',BLUE,False),('menu_100_best',PURPLE,False)]:
            b=values[fig,field]
            base=0.
            xx=[]
            yy=[]
            for u in sorted(set([0.,5.,*b])):
                if u>5:continue
                higher=100.*sum(q<=u for q in b)/len(b)
                xx.extend([u,u])
                yy.extend([base,higher])
                base=higher
            line(c,(X,Y),xx,yy,color,2.3,solid)
    c.label(630,507,'Allowed distance in round trips to the opposite corner',16,INK,'middle',True)
    c.label(630,548,'The menu includes the main design, the first layer alone and the three joint designs. Each step uses the actual shortest distance.',15,MUTED,'middle')
    c.label(630,575,'The vertical scale is a percentage of plotted settings, not a probability over random channels. Repeated geometries keep their figure-specific role.',14,MUTED,'middle')
    return c.finish()


def draw(points,distances):
    return {'visit-09.svg':map_design(points),'visit-10.svg':splits(points),
            'visit-11.svg':users(points),'distance.svg':fractions(points,distances)}


def read_rows(p):
    with p.open(encoding='utf8',newline='')as f:
        return [{k:(v if k=='code' else float(v)) for k,v in r.items()}for r in csv.DictReader(f)]


def render(folder=HOME):
    return draw(read_rows(folder/'points.csv'),read_rows(folder/'distances.csv'))


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--tables',type=Path,default=HOME)
    cli.add_argument('--output',type=Path)
    args=cli.parse_args()
    files=render(args.tables)
    if args.output:
        args.output.mkdir(parents=True,exist_ok=True)
    for name,text in files.items():
        if args.output:
            with (args.output/name).open('xb')as f:
                f.write(text.encode('utf8'))
        else:
            need((HOME/name).read_bytes()==text.encode('utf8'),name)
        print(name)
