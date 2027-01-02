"""Plot physical gains supported by two separately computed candidate families."""
import argparse
from chartformat import *


def select(rows,figure,axis='columns'):
    return [r for r in rows if int(r['figure'])==figure and r['axes']==axis]


def heat(c,data):
    colors=('#a34535','#ecd2bf','#f1f5e9','#a2d7c7','#1d907e','#005748')
    v1=[float(r['minimum'])/float(r['upper']) for r in data]
    peak=max(1.1,max(v1))
    shade=lambda x:ramp(colors[:3],x)if x<1. else ramp(colors[2:],(x-1.)/(peak-1.))
    for i in range(100):
        x=i/99.
        a=2*x if x<.5 else 1.+(2*x-1)*(peak-1.)
        rectangle(c,728+3.8*i,112,3.95,12,shade(a))
    for x,t in [(728,'0'),(918,'1'),(1108,f'{peak:.2f}')]:
        c.label(x,145,t,13,MUTED,'middle')
    c.label(47,127,'Lower achieved SNR  /  stationary upper bound',17,INK,bold=True)
    c.label(47,153,'Green cells exceed the bound in both independent optimizations.',14,MUTED)
    for j,k in enumerate([8,16,32]):
        for i,n in enumerate([6,8,10]):
            items=[r for r in data if int(r['users'])==k and int(r['first'])==n**2]
            need(len(items)==n*n,'surface count')
            x=69+i*390;y=225+j*319
            step=217./n
            count=sum(r['both_beat_upper']=='True' for r in items)
            c.label(x,y-23,f'{n} × {n}    ·    K = {k}',16,INK,bold=True)
            c.label(x+288,y-23,f'{count}/{n*n}',16,GREEN,'end',True)
            for r in items:
                a,b=map(int,(r['second_rows'],r['second_cols']))
                ratio=float(r['minimum'])/float(r['upper'])
                left=x+(b-1)*step;top=y+(n-a)*step
                rectangle(c,left,top,step-.9,step-.9,shade(ratio))
                if r['both_beat_upper']=='True':
                    c.dot(left+.5*step-.45,top+.5*step-.45,INK if ratio<=1.+.52*(peak-1.)else 'white',1.5)
            for z in range(n):
                c.label(x+(z+.5)*step,y+236,z+1,12,MUTED,'middle')
                c.label(x-11,y+217-(z+.5)*step+4,z+1,12,MUTED,'end')
            top=max(items,key=lambda r:float(r['minimum']))
            c.label(x+240,y+46,'Peak',13,MUTED)
            c.label(x+240,y+73,f"{float(top['minimum'])/float(top['upper']):.2f}",18,INK,bold=True)
            c.label(x+240,y+121,'Shape',13,MUTED)
            c.label(x+240,y+145,f"{top['second_rows']} × {top['second_cols']}",15,INK,bold=True)
    c.label(39,1149,'Each cell is one mobile-layer shape. Row count increases upward and column count increases to the right.',14,INK)
    c.label(39,1176,'Dots and counts require both candidates to clear the bound by more than 10⁻⁶. An unmarked cell is inconclusive.',14,MUTED)


def make():
    data=load_table('joint-axes')
    c=Canvas(1180,1210,'9     |     Does translation beat every fixed phase choice?',
       'The denominator bounds every stationary design on the same first layer. The numerator uses the smaller of MATLAB and Python returns.')
    heat(c,select(data,9))
    return {'comm-bound':c.finish()}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output')
    chartfile(make(),p.parse_args().output)
