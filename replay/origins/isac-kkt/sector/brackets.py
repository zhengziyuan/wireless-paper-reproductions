"""Compare numerical margins and support bounds for the two sector runs."""
import csv
import statistics as st
from feasible import HERE,need,load
from sector_report import Chart,INK,SLATE,BLUE,TEAL,ORANGE,as_csv


def stats(data=None,source=None):
    if data is None:data=load(HERE/'certificates')
    if source is None:source=list(csv.DictReader((HERE/'designs.csv').read_text('utf8').splitlines()))
    need(len(source)==len(data)==600,'design coverage')
    rows=[]
    for p,q in zip(source,data,strict=True):
        need(int(p['id'])==q['id'] and int(p['seed'])==q['seed'],'pair')
        b=q['actual']
        rows.append(dict(mode=p['mode'],seed=q['seed'],old_band=float(p['old_band']),
          first_band=float(p['new_band']),final_band=q['upper'],grid_before=float(p['original_grid']),
          grid_after=b['nmse'],rate_before=float(p['original_rate']),rate_after=b['rate'],
          earlier=float(p['gap']),strict=q['strict_gap'],
          original_margin=min(float(p['sinr_margin']),float(p['power_margin'])),
          minimum=q['margin'],action=q['action']))
    sets=[]
    for i in range(0,600,100):
        block=rows[i:i+100]
        need(len({v['mode']for v in block})==1 and sorted(v['seed']for v in block)==list(range(1,101)),
             'corresponding channels')
        gains=[v['old_band']-v['final_band']for v in block]
        rec=dict(mode=block[0]['mode'],count=len(block))
        for key in ('old_band','first_band','final_band','grid_before','grid_after','rate_before','rate_after'):
            rec[key]=st.mean(v[key]for v in block)
        rec.update(gain=st.mean(gains),se=st.stdev(gains)/10,improved=sum(v>1.e-6 for v in gains),
            grid_loss=sum(q['grid_after']-q['grid_before']>1.e-6 for q in block),
            earlier_negative=sum(v['original_margin']<0. for v in block),
            minimum=min(v['minimum']for v in block),widest=max(v['strict']for v in block),
            no_change=sum(v['action']in ('reference','kept_reference')for v in block))
        sets.append(rec)
    counts=[dict(exponent=i,threshold=10.**i,**{key:sum(v[key]<=10.**i for v in rows)
            for key in ('earlier','strict')})for i in range(-12,-1)]
    return rows,sets,counts


def draw(group,counts):
    c=Chart(1260,706,'ISAC    /    How close is the new beam to the finite optimum?',
      '30 dBm   ·   b = 2   ·   600 matched channels and poses   ·   The angular integration rule and the four service thresholds remain fixed.')
    c.label(35,127,'A     Difference between beam error and lower bound',18,INK,bold=True)
    c.label(655,127,'B     Solid-angle error reduction by configuration',18,INK,bold=True)
    c.label(35,154,'Number of cases within the threshold',15,SLATE)
    c.label(655,154,'Final beam versus the original design     ·     mean ± 1.96 SE',15,SLATE)
    def dot(x,y,col,r=4.8):
        c.data.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{col}"/>')
    def X(x):return 84+(x+12)*50
    def Y(a):return 485-a*.45
    for y in range(0,601,100):
        c.path([(84,Y(y)),(584,Y(y))])
        c.label(71,Y(y)+5,str(y),14,SLATE,'end')
    for i in range(-12,-1,2):
        c.label(X(i),511,str(i),14,SLATE,'middle')
    for j,(key,name,col) in enumerate([('earlier','First pass',ORANGE),('strict','Final checks',TEAL)]):
        x=84+180*j
        c.path([(x,182),(x+24,182)],col,2.)
        dot(x+12,182,col)
        c.label(x+34,187,name,14,col,bold=True)
        pts=[(X(d['exponent']),Y(d[key])) for d in counts]
        c.path(pts,col,2.3)
        for a,b in pts:dot(a,b,col,4.3 if j==0 else 3.7)
    c.label(334,545,'log10 of NMSE threshold',15,SLATE,'middle')
    def U(t):return 873+28000.*t
    for v in [0.,.003,.006,.009,.012]:
        c.path([(U(v),197),(U(v),485)])
        c.label(U(v),511,f'{v:.3f}',14,SLATE,'middle')
    for j,d in enumerate(group):
        y=218+49*j
        label=d['mode'].replace('+','  /  ').replace('None','absent').replace('Rot','rotates').replace('Fix','fixed')
        c.label(655,y+5,label,15,INK,bold=True)
        a=d['gain'];e=1.96*d['se']
        l,r=U(a-e),U(a+e)
        need(l>=U(0.) and r<=U(.012),'chart limits')
        c.path([(l,y),(r,y)],BLUE,2.2)
        for x in (l,r):c.path([(x,y-6),(x,y+6)],BLUE,1.6)
        dot(U(a),y,BLUE)
        c.label(U(a),y-10,f'{a:.5f}',13,BLUE,'middle',True)
    c.label(1041,545,'Reduction in NMSE',15,SLATE,'middle')
    c.path([(33,573),(1227,573)])
    prior=counts[6]['earlier']
    neg=sum(t['earlier_negative']for t in group)
    c.label(35,607,f'At 1e-6 the count rises from {prior} to {counts[6]["strict"]}. The first pass allowed small service deficits in {neg} cases.',16,INK,bold=True)
    c.label(35,637,'The final check requires all four re-evaluated margins to be nonnegative. Curves count complete designs, including retained originals.',15,SLATE)
    c.label(35,668,'The bound concerns the fixed quadrature and frozen mechanical settings. It does not bound integration error or rule out a better pose.',15,SLATE)
    return c.end()


def render(data=None,source=None):
    rows,group,counts=stats(data,source)
    return {'checked.csv':as_csv(rows),'protected.csv':as_csv(group),'widths.csv':as_csv(counts),
            'protected.svg':draw(group,counts)}


if __name__=='__main__':
    for name,s in render().items():
        need((HERE/name).read_text('utf8')==s,'brackets '+name)
    print('Checked 600 service margins against both sets of bounds.')
