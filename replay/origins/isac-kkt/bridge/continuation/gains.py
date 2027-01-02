"""Post-optimization trade-offs for the separate 30 dBm bridge experiment.

Read only the selected controls' scores and the complete budget counts.
Each output row uses one setting, draw and startup family as its unit.
"""
from pathlib import Path
from html import escape
from io import StringIO
import csv
import argparse

HERE=Path(__file__).resolve().parent
CASES=(('cold','extra'),('restart','matched'),('restart','extra'))
EPS=1e-6


def need(ok,key):
    if not ok:
        raise ValueError(key)


def rows(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def summarize(folder=HERE):
    base=rows(folder/'selected.csv')
    stats={(r['family'],r['stage']):r for r in rows(folder/'budget.csv')}
    identity={(r['id'],r['family'],r['draw'])for r in base}
    need(len(base)==len(identity)==220 and len(stats)==6,'complete selection')
    for r in base:
        for step in ('initial','matched','rescue'):
            rate,error,val=(float(r[step+'_'+x])for x in ('rate','nmse','utility'))
            need(abs(rate-10*error-val)<2e-10,'utility identity')
    for key,stage in CASES:
        a=[r for r in base if r['family']==('0'if key=='cold' else '1')]
        m=stats[key,stage]
        denom=int(m['draws'])
        prefix='rescue_'if stage=='extra'else'matched_'
        need(len(a)==int(stats[key,'original']['misses']),'entry rule')
        def change(r,k):
            return float(r[prefix+k])-float(r['initial_'+k])
        for power in range(-6,1):
            cut=10.**power
            need(all(abs(change(r,'utility')-cut)>1e-10 for r in a),'score precision')
            better=[r for r in a if change(r,'utility')>cut]
            u=sum(change(r,'rate') < -EPS for r in better)
            v=sum(change(r,'nmse') > EPS for r in better)
            need(all(not(change(r,'rate') < -EPS and change(r,'nmse') > EPS)for r in better),'exclusive')
            if power==-6:
                need(len(better)==int(m['improved']),'matched utility count')
                need(all(abs(change(r,k)-t)>1e-10 for r in better
                         for k,t in [('rate',-EPS),('nmse',EPS)]),'classification margin')
            yield dict(family=key,stage=stage,total=denom,attempts=len(a),cutoff=f'1e{power}',
                       improved=len(better),rate_lower=u,error_higher=v,neither=len(better)-u-v)


INK='#182F43'
SUB='#465E70'
GRID='#D5E0E5'
TEAL='#006C68'
BLUE='#385390'
RUST='#B34A24'
PURPLE='#72448E'


def draw(table):
    title='What changed after the stopping checks?'
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1240" height="845" viewBox="0 0 1240 845" role="img" aria-labelledby="head note">',
         f'<title id="head">{title}</title>',
         '<desc id="note">Counts of utility gains and their associated losses in rate or sensing accuracy.</desc>',
         '<rect width="1240" height="845" fill="#FFFFFF"/>',
         '<g font-family="DejaVu Sans, Arial, sans-serif">']
    def label(x,y,t,size=16,ink=INK,align='start',weight=400):
        svg.append(f'<text x="{x:g}" y="{y:g}" text-anchor="{align}" font-size="{size}" fill="{ink}" font-weight="{weight}">{escape(str(t))}</text>')
    def rect(x,y,w,h,c):
        svg.append(f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h}" fill="{c}"/>')
    label(34,44,title,30,weight=700)
    label(34,78,'30 dBm   /   100 paired channels per setting   /   Utility = sum rate − 10 × normalized pattern error',17,SUB)
    label(34,116,'Controls above each utility gain threshold',21,weight=600)
    for x,c,t in [(648,BLUE,'140-step cap only'),(896,TEAL,'After extra searches')]:
        rect(x,103,22,12,c)
        label(x+31,115,t,16,c,weight=600)
    groups={p:[r for r in table if (r['family'],r['stage'])==p]for p in CASES}
    for j,(family,head,top) in enumerate([('cold','Independent starts',30),('restart','Shared candidates',200)]):
        x=85+611*j
        a=groups[family,'extra'][0]
        label(x-50,160,head+'    /    '+str(a['attempts'])+' of '+format(a['total'],',')+' checked further',18,weight=600)
        bottom=428
        for value in range(0,top+1,5 if j==0 else 50):
            y=bottom-234*value/top
            rect(x-24,y-.5,530,1,GRID)
            label(x-36,y+5,value,15,SUB,'end')
        for k in range(7):
            label(x+81*k,452,'1e'+str(k-6),15,SUB,'middle')
        label(x+243,485,'Utility increase above threshold',15,SUB,'middle')
        for stage in (['matched','extra'] if j else ['extra']):
            dx=0 if not j else -15 if stage=='matched' else 15
            ink=TEAL if stage=='extra' else BLUE
            for k,v in enumerate(groups[family,stage]):
                height=234*v['improved']/top
                X=x+81*k+dx
                if height:rect(X-12,bottom-height,24,height,ink)
                label(X,bottom-height-7,v['improved'],13,ink,'middle',600)
    rect(34,510,1165,1,GRID)
    label(34,553,'When utility rose by more than 1e−6',21,weight=600)
    for i,(c,t) in enumerate([(RUST,'Rate fell'),(PURPLE,'Error rose'),(TEAL,'Neither')]):
        label(925+111*i,584,t,15,c,'middle',600)
    for j,p in enumerate([('cold','extra'),('restart','extra')]):
        y=619+49*j
        r=groups[p][0]
        n=r['improved']
        label(34,y+5,['Independent','Shared'][j]+'   (n = '+str(n)+')',16,weight=600)
        x=258
        for i,(c,k) in enumerate([(RUST,'rate_lower'),(PURPLE,'error_higher'),(TEAL,'neither')]):
            w=578*r[k]/n
            if w:rect(x,y-11,w,22,c)
            x+=w
            label(925+111*i,y+5,r[k],17,c,'middle',600)
    label(34,725,'Shares above are conditional on improved utility after the full search. Numbers at right are counts.',17)
    label(34,759,'A loss means the sum rate fell or the normalized pattern error rose by more than 1e−6 in its own units.',16,SUB)
    label(34,790,'The two losses cannot occur together when utility rises. Changes within tolerance count as neither loss.',16,SUB)
    label(34,819,'A shared candidate can reuse the same channel as an independent start. These controls are paired observations.',16,SUB)
    return '\n'.join(svg+['</g></svg>',''])


def products(folder=HERE):
    table=list(summarize(folder))
    out=StringIO(newline='')
    w=csv.DictWriter(out,fieldnames=list(table[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(table)
    return {'gains.csv':out.getvalue(),'gains.svg':draw(table)}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path)
    destination=parser.parse_args().out
    result=products()
    if destination:
        destination.mkdir(exist_ok=False,parents=True)
    for name,txt in result.items():
        if destination:
            (destination/name).write_bytes(txt.encode('utf8'))
        else:
            need((HERE/name).read_bytes()==txt.encode('utf8'),name)
    print('OK 21 thresholds by startup and budget, two panels and conditional counts')
