"""Vector charts from the numerical tables of the two-leg comparison."""
from pathlib import Path
import csv
import io
import math
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from chartformat import (Canvas,key,line,need,INK,MUTED,GREY,BLUE,GREEN,ORANGE,
                         PURPLE,GOLD)

SCALES=('archived','declared')
NAMES=('Recovered gain','Single-PRI assumption')
COLUMNS=(96,680)
ROWS=(192,569)
W,H=435,219


def ticks(vals,origin):
    lo=min(vals);hi=max(vals)
    if origin:
        hi=max(0.,hi);lo=min(0.,lo)
    if hi-lo<1.e-5:
        hi+=1.e-5;lo-=1.e-5
    d=(hi-lo)/4.
    unit=10.**math.floor(math.log10(d))
    gap=next(k*unit for k in [1.,1.5,2.,2.5,3.,4.,5.,6.,8.,10.] if k*unit>=d)
    return [k*gap for k in range(math.floor(lo/gap),math.ceil(hi/gap)+1)]


def frame(c,col,row,f,ys,heading):
    left=COLUMNS[col]
    top=ROWS[row]
    xs=[15+3*i if f==15 else i+1 for i in range(6)]
    X=lambda u:left+W*(u-xs[0])/(xs[-1]-xs[0])
    Y=lambda u:top+H*(ys[-1]-u)/(ys[-1]-ys[0])
    c.label(left,top-22,heading,16,INK,bold=True)
    for q in ys:
        c.line(left,Y(q),left+W,Y(q),MUTED if q==0 else GREY,1.3 if q==0 else 1.)
        c.label(left-12,Y(q)+5,format(q,'.7g'),14,MUTED,'end')
    for q in xs:c.label(X(q),top+H+23,q,14,MUTED,'middle')
    c.label(left+W/2,top+H+47,'Power (dBm)'if f==15 else 'Target count',14,MUTED,'middle')
    return X,Y,xs


def points(table,f,gain,path=False):
    a=[r for r in table if int(r['figure'])==f and r['scale']==gain
             and (not path or r['law']=='path')]
    a.sort(key=lambda r:int(r['point']))
    need([int(t['point'])for t in a]==list(range(6)),'abscissae')
    return a



def group(c,row,keys):
    for i,(_,name,color,dash)in enumerate(keys):
        key(c,44+i*282,114+row*388,name,color,'7 5'if dash else 'none',not dash)


def chart(c,col,row,f,data,keys,heading,origin=True):
    curves=[([float(r[n])for r in data],colr,dash)for n,_,colr,dash in keys]
    ys=ticks([v for a,_,_ in curves for v in a],origin)
    X,Y,xs=frame(c,col,row,f,ys,heading)
    for v,colr,dashed in curves:
        line(c,(X,Y),xs,v,colr,2.3,not dashed)
        if not dashed:
            for x,y in zip(xs,v,strict=True):c.dot(X(x),Y(y),colr,3.6,True)


def physical(f,a,e):
    top=[('b0_after','Continuous RIS',BLUE,True),
         ('b2_after','2-bit RIS',PURPLE,False),
         ('b1_after','1-bit RIS',ORANGE,False),
         ('mis_after','Sliding MIS',GREEN,False)]
    bottom=[('b1_path_minus_program','1-bit vs program',ORANGE,False),
            ('b2_path_minus_program','2-bit vs program',PURPLE,False),
            ('b1_path_minus_normal','1-bit vs normal',ORANGE,True),
            ('b2_path_minus_normal','2-bit vs normal',PURPLE,True)]
    title='Power sweep, four targets'if f==15 else 'Target sweep, 30 dBm'
    c=Canvas(1170,909,'Figure %d   /   %s'%(f,title),
       'Two-leg plane wave. A 10 × 10 programmable RIS may reset for each target. The sliding layer uses a shared 10 × 10 and 8 × 8 pair.')
    group(c,0,top);group(c,1,bottom)
    for i,name in enumerate(SCALES):
        chart(c,i,0,f,points(a,f,name,True),top,NAMES[i]+'   /   minimum SINR (dB)',False)
        chart(c,i,1,f,points(e,f,name),bottom,NAMES[i]+'   /   path minus reference (dB)')
    c.label(35,875,'The bottom panels compare feasible RIS designs after optimization at each incidence. Zero means the two weakest-target scores agree.',15,MUTED)
    return c.finish()



def improvements(data):
    series=[('mis_increment','MIS improvement',GREEN,False),
            ('b1_gain','1-bit improvement',ORANGE,False),
            ('b2_gain','2-bit improvement',PURPLE,True)]
    c=Canvas(1170,909,'What changed after a longer search?',
             'Same illumination on both sides. Gain over the earlier MIS pair or the first discrete RIS search, in dB. Scales vary by panel.')
    for row,f in enumerate((15,16)):
        group(c,row,series)
        for i,name in enumerate(SCALES):
            chart(c,i,row,f,points(data,f,name,True),series,'Figure %d   /   '%f+NAMES[i]+'   /   gain (dB)')
    c.label(35,875,'Each setting keeps its earlier feasible solution. Gains compare the minimum across targets before and after each search.',15,MUTED)
    return c.finish()


def margins(data):
    series=[('b1_margin','1-bit RIS bound',ORANGE,False),
            ('b2_margin','2-bit RIS bound',PURPLE,False),
            ('b0_margin','Continuous RIS bound',BLUE,True)]
    c=Canvas(1170,909,'Can another electronic design close the gap?',
             'Feasible MIS minus the upper bound for an independently reprogrammable RIS, in dB. Both use the two-leg plane wave.')
    for row,f in enumerate((15,16)):
        group(c,row,series)
        for i,name in enumerate(SCALES):
            chart(c,i,row,f,points(data,f,name,True),series,'Figure %d   /   '%f+NAMES[i]+'   /   margin (dB)')
    c.label(35,875,'A positive margin rules out that electronic benchmark within numerical precision. A negative margin alone does not establish the reverse.',15,MUTED)
    return c.finish()



def sensitivity(e,mode):
    a='Phase only'if mode=='phase'else 'Phase and relative spreading'
    series=[(mode+'_'+n,k,col,flag)for n,k,col,flag in (
            ('mis_fixed','MIS held',GREEN,True),('mis_fit','MIS refit',GREEN,False),
            ('b1_fit','1-bit RIS refit',ORANGE,False),('b2_fit','2-bit RIS refit',PURPLE,False))]
    c=Canvas(1170,909,'Two 10 m legs   /   '+a,
             'Spherical-wave score minus its plane-wave counterpart. The carrier wavelength and centre gain are fixed. Scales vary by panel.')
    for row,f in enumerate((15,16)):
        group(c,row,series)
        for i,name in enumerate(SCALES):
            chart(c,i,row,f,points(e,f,name),series,'Figure %d   /   '%f+NAMES[i]+'   /   change (dB)')
    c.label(35,875,'Held uses the same physical phases. Refit allows new commands for that propagation model. All scores include interference from other echoes.',15,MUTED)
    return c.finish()


def render(folder=HERE,tables=None):
    def read(name):
        k=name+'.csv'
        content=(folder/k).read_text('utf8')if tables is None else tables[k]
        return list(csv.DictReader(io.StringIO(content)))
    a=read('comparison')
    e=read('effect')
    return {'physical-15.svg':physical(15,a,e),'physical-16.svg':physical(16,a,e),
            'improvements.svg':improvements(a),'margins.svg':margins(a),
            'phase.svg':sensitivity(e,'phase'),'spread.svg':sensitivity(e,'spread')}


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--tables',type=Path,default=HERE)
    cli.add_argument('--out',type=Path)
    a=cli.parse_args()
    if a.out:a.out.mkdir(parents=True)
    for k,data in render(a.tables).items():
        if a.out:
            with (a.out/k).open('x',encoding='utf8',newline='\n')as f:f.write(data)
        else:
            need(data==(HERE/k).read_text('utf8'),'render '+k)
        print(k)
