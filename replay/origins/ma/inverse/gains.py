"""Draw comparisons from the checked rates, without reading any graphics."""
from pathlib import Path
import math
import csv
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from plots import Frame, lane, GREEN, BLUE, PURPLE, RED, BROWN, TEXT, require

FACTOR='Rician factor (dB)'
X=list(range(-20,31,5))


def limits(series):
    """About six intervals on a decimal scale, including zero for gaps."""
    y=[v for a in series for _,v in a['values']]
    low,high=min(y),max(y)
    span=high-low
    base=10.**math.floor(math.log10(span/6.))
    step=next(u*base for u in (1,2,2.5,5,10) if span/(u*base)<=6.5)
    a=math.floor(low/step+1.e-10)
    b=math.ceil(high/step-1.e-10)
    return [k*step for k in range(a,b+1)]


def panel(p,index,heading,rows,spec):
    series=[]
    for column,color,style in spec:
        values=[(int(r['db']),float(r[column])if isinstance(column,str)else column(r))for r in rows]
        series.append(lane(values,color,style))
    p.panel(index,heading,FACTOR,series,X,limits(series))


def bounds(rows):
    p=Frame('How much is lost at each bound?',
            'Fig. 7 companion  /  6 antennas, 5 users, 1 W  /  Same 50 mobile layouts and equal stream powers in every line.',
            'The gap to L* is the remaining Jensen gap. It persists even when the mean inverse is evaluated exactly.',2)
    p.legend([('Original lower L0',RED,False),('Rank-one lower L1',BROWN,True),
              ('Mean inverse L*',BLUE,False),('Integrated rate R',GREEN,False),
              ('Upper U',PURPLE,'dotted')])
    curves=[('L0',RED,False),('L1',BROWN,True),('Lstar',BLUE,False),
            ('original',GREEN,False),('upper',PURPLE,'dotted')]
    panel(p,0,'A    Mean sum rate  (bit/s/Hz)',rows,curves)
    panel(p,1,'B    Absolute gap to R  (bit/s/Hz)',rows,
          [(lambda r,k=k:abs(float(r[k])-float(r['original'])),c,d)for k,c,d in curves])
    return p.close()


def sampling(rows):
    p=Frame('Can the fading sample change the sign?',
            'Fig. 7 companion  /  Mobile minus fixed at equal powers. Subtract the integrated gain on the same 50 layouts.',
            'Right panel divides by the conditional standard error over fresh fading. The two guides are descriptive. Layout uncertainty is separate.',2)
    p.legend([('Original 10 draws',RED,True),('1,000 in physical coordinates',BLUE,False),
              ('1,000 after rotation',GREEN,False),('Zero error',TEXT,'dotted'),
              ('Two standard errors',BROWN,'dotted')])
    zero=(lambda r:0.,TEXT,'dotted')
    panel(p,0,'A    Error in mean gain  (bit/s/Hz)',rows,
          [zero,('e_short',RED,True),('e_raw',BLUE,False),('e_rotated',GREEN,False)])
    panel(p,1,'B    Standardized error on fresh draws',rows,
          [zero,(lambda r:-2.,BROWN,'dotted'),(lambda r:2.,BROWN,'dotted'),
           ('raw_standardized_error',BLUE,False),('rotated_standardized_error',GREEN,False)])
    return p.close()


def starts(rows):
    p=Frame('How much does an extra position search buy?',
            'Fig. 7 companion  /  Paired change in integrated sum rate (bit/s/Hz). Bars extend two standard errors across the 50 layouts.',
            'Top row starts at the saved mobile positions. Bottom row compares two initializations with a direct search from the fixed array.',4)
    p.legend([('L* search',BLUE,False),('Direct search',GREEN,False),
              ('Common placement alone',RED,False),('Common then direct',PURPLE,False)])
    for j,(caption,items) in enumerate([
            ('Change from the saved design',[('delta_inverse',BLUE),('delta_rate',GREEN)]),
            ('Change from a lattice-start search',[('delta_frame',RED),('delta_warm',PURPLE)])]):
        for i,part in enumerate((rows[:6],rows[6:])):
            labels=[r['db']+' dB' for r in part]
            groups=[([dict(mean=float(r[k]),se=float(r[k+'_se_layout'])) for r in part],c)for k,c in items]
            idx=2*j+i
            p.interval_panel(idx,chr(65+idx)+'    '+caption,labels,groups,.0005 if j==0 else .005)
    return p.close()


def choices(rows):
    p=Frame('A tighter bound and a better position are different questions',
            'Fig. 7 companion  /  All gains compare integrated rates to the saved L0 design. Each search has its own optimization cost.',
            'A win requires more than 0.0000001 bit/s/Hz. The best of eight includes the saved design and is selected separately on each layout.',2)
    items=[('L* from saved',BLUE,True),('Direct from saved',GREEN,False),
           ('Direct from lattice',RED,True),('Direct from common',PURPLE,False),
           ('Best of eight',BROWN,'dotted')]
    p.legend(items)
    fields=['delta_inverse','delta_rate','delta_cold','delta_seeded','gain']
    for i,(title,suffix) in enumerate([('A    Mean rate change  (bit/s/Hz)',''),('B    Layouts with a gain  (out of 50)','_wins')]):
        panel(p,i,title,rows,[(k+suffix,c,d) for k,(_,c,d)in zip(fields,items,strict=True)])
    return p.close()


def make(folder=HERE):
    rows=list(csv.DictReader((folder/'summary.csv').read_text('utf8').splitlines()))
    require([int(z['db'])for z in rows]==X and all(int(z['layouts'])==50 for z in rows),'levels')
    return {fn.__name__+'.svg':fn(rows)for fn in (bounds,sampling,starts,choices)}


if __name__=='__main__':
    for name,source in make().items():
        require((HERE/name).read_text('utf8')==source,name)
    print('Four rate, uncertainty and initialization comparisons rebuilt.')
