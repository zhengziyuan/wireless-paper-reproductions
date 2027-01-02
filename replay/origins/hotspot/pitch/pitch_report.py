"""Tabulate service and the sampled protection limit from physical witnesses."""
import argparse
import csv
import io
import math
from pathlib import Path
from delivery import read,verify,rules,designs,METHODS,HERE,need
from plots import Canvas,INK,MUTED,GREY,GREEN,ORANGE,BLUE,PURPLE


def csv_string(rows):
    stream=io.StringIO()
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def same(x,y):
    a,b=[csv.reader(io.StringIO(u))for u in (x,y)]
    need(next(a)==next(b),'unchanged header')
    for u,v in zip(a,b,strict=True):
        for i,j in zip(u,v,strict=True):
            if i!=j:need(math.isclose(float(i),float(j),abs_tol=1.e-8),'CSV consistency')


def drawing(rows,services,regions):
    c=Canvas(1152,712,'Case 13    /    Moving the satellite phase centres',
        '4 × 4 feeds    •    100 W    •    Fixed locations for 15 protected receivers    •    Hotspot muted in A, served in B')
    c.label(32,115,'A    Protected users  ·  ratio of mean powers (dB)',17,bold=True)
    c.dot(601,110,GREEN,4)
    c.label(613,115,'Admits +3 dB',14,GREEN,bold=True)
    c.dot(760,110,ORANGE,4,True)
    c.label(771,115,'Below target',14,ORANGE,bold=True)
    c.line(898,110,922,110,PURPLE,1.8,'4 3')
    c.label(932,115,'Nominal 200 mm',14,PURPLE,bold=True)
    x0,x1=86,1090
    X=lambda mm:x0+(x1-x0)*(float(mm)-100.)/900.
    low=min(0,math.floor(min(q['lower_db']for q in rows)))
    high=max(4,math.ceil(max(q['upper_db']for q in rows)))
    step=math.ceil((high-low)/8)
    high=low+step*math.ceil((high-low)/step)
    Y=lambda t:363-(t-low)*211/(high-low)
    for k in range(low,high+1,step):
        c.label(x0-14,Y(k)+4,k,13,MUTED,'end')
        c.line(x0-5,Y(k),x1+5,Y(k))
    c.line(x0-5,Y(3.),x1+5,Y(3.),INK,1.6,'6 4')
    c.label(x1+11,Y(3.)+5,'+3',13,INK,bold=True)
    c.line(X(200),140,X(200),368,PURPLE,1.8,'4 3')
    for q in rows:
        c.dot(X(q['mm']),Y(q['lower_db']),GREEN if q['admit'] else ORANGE,4.7,not q['admit'])
    c.label(x0-12,389,'Test',13,MUTED,'end',True)
    for r in regions:
        color={'yes':GREEN,'no':ORANGE,'unknown':INK}[r['status']]
        c.line(X(r['left_mm']),384,X(r['right_mm']),384,color,10)
    for r in regions:
        if r['status']=='unknown':
            a=X((float(r['left_mm'])+float(r['right_mm']))/2.)
            c.line(a,377,a,391,INK,1.2)
    for mm in range(100,1001,100):
        c.label(X(mm),411,str(mm),13,MUTED,'middle')
    c.label(586,437,'Pitch (mm)     •     Strip shows intervals checked between samples. Black ticks mark unresolved transitions.',
             14,MUTED,'middle')
    c.label(32,488,'B    One hotspot served  ·  bit/s/Hz',17,bold=True)
    c.dot(495,483,BLUE,4)
    c.label(508,488,'1,000 draws  ±  1.96 SE',14,BLUE,bold=True)
    c.dot(746,483,INK,4,True)
    c.label(759,488,'From mean powers',14,INK,bold=True)
    c.label(1068,488,'Sample mean',14,MUTED,'middle',True)
    t=max(max(r['mean_rate']+1.96*r['rate_se'],r['moment_rate'])for r in services)
    step=max(1,math.ceil(t/5.))
    X2=lambda r:340+640*r/(5*step)
    for n in range(6):
        a=X2(n*step)
        c.line(a,507,a,665,GREY)
        c.label(a,688,n*step,13,MUTED,'middle')
    for j,q in enumerate(services):
        label={'NoRIS':'Direct','TwoStage':'Two-stage','AO':'Alternating'}[q['method']]
        y=521+26*(j%3)+78*(j//3)
        if j%3==1:c.label(43,y+4,str(q['mm'])+' mm',15,INK,bold=True)
        c.label(308,y+4,label,14,INK,'end')
        mu=q['mean_rate'];err=q['rate_se']*1.96
        c.line(X2(0),y,X2(mu),y,'#bed2e7',4)
        c.line(X2(mu-err),y,X2(mu+err),y,BLUE,2)
        for val in (mu-err,mu+err):c.line(X2(val),y-4,X2(val),y+4,BLUE,1.5)
        c.dot(X2(q['moment_rate']),y,INK,5.9,True)
        c.dot(X2(mu),y,BLUE,3.3)
        c.label(1068,y+4,f'{mu:.4f}',14,BLUE,'middle',True)
    if len(services)>3:c.line(32,586,1118,586)
    return c.finish()


def make(folder,bounds=None,cells=None):
    rows=rules(bounds or folder)
    choices=designs(rows)
    need(1<=len(choices)<=2,'service examples')
    rates=[]
    for v in choices:
        s=read(folder/f'layout-{v:04d}.json')
        need(s['mm']==v,'selected configuration')
        rates.extend(verify(s))
    limits=(cells or folder)/'intervals.csv'
    regions=list(csv.DictReader(io.StringIO(limits.read_text('utf8'))))
    need(float(regions[0]['left_mm'])==100 and float(regions[-1]['right_mm'])==1000,'domain')
    for q in rows:
        z=[v['status']for v in regions if float(v['left_mm'])<=q['mm']<=float(v['right_mm'])]
        need(('yes' if q['admit']else 'no')in z and len(z)==1,'independent interval test')
    return dict(pitch=csv_string(rows),rates=csv_string(rates),svg=drawing(rows,rates,regions))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    p.add_argument('--layouts',type=Path,default=HERE)
    p.add_argument('--bounds',type=Path,default=HERE)
    p.add_argument('--cells',type=Path,default=HERE)
    a=p.parse_args()
    data=make(a.layouts,a.bounds,a.cells)
    if a.output:a.output.mkdir(parents=True)
    for file,k in [('pitch.csv','pitch'),('rates.csv','rates'),('pitch.svg','svg')]:
        if a.output:(a.output/file).write_bytes(data[k].encode('utf8'))
        else:
            old=(HERE/file).read_text('utf8')
            if k=='svg':need(old==data[k],'rendered pitch study')
            else:same(old,data[k])
    print(data['rates'])
