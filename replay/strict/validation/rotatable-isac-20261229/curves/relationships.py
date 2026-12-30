"""Cross-figure constraints from the objective and shared rotation widths."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import math
import json
from paper_axes import SOURCE,DIGEST,axes,need,DIRECT,ROTATE,TRADE

HERE=Path(__file__).resolve().parent
TRIPLES=((2,4,6),(3,5,7),(8,9,10),(11,12,13),(14,15,16))
QUANTITIES=('utility','rate','nmse')
# Conversion from normalized range fractions to conservative rounding cushions.
SCALE=2e-5
RANGE_ERROR=1e-3


def read(p):
    return json.loads(p.read_text(encoding='utf8'))


def panel_values(panel):
    return panel['ticks'][-1]-panel['ticks'][0]


def checked(src):
    need(src['source']==SOURCE and src['sha256']==DIGEST,'v2 reference identity')
    figures=src['figures']
    need(set(figures)==set(map(str,range(2,18))),'sixteen panels')
    for key,p in figures.items():
        f=int(key)
        name,x,tags=axes(f)
        need((p['axis'],p['domain'],p['order'])==(name,x,tags),'axes')
        need(list(p['series'])==tags,'path order')
        for tag in tags:
            series=p['series'][tag]
            x0,y=series['x'],series['y']
            need(len(x0)==len(y)>0 and all(p['ticks'][0]<=r<=p['ticks'][-1]for r in y),'ordinates')
            if f<17:
                need(x==x0,'horizontal grid')
            else:
                need(all(.3<=r<=1 for r in x0),'decreasing NMSE axis')
    return figures


def orientation(tag,v):
    if tag in DIRECT:
        a,b=tag.split('+')
        return (int(a=='Rot')*90, None if b=='None' else int(b=='Rot')*90)
    a,b=tag.split('/')
    if a=='BS':return (v,None if b=='no RIS'else int(b))
    return int(b),v


def triples(figures):
    out=[]
    joint=defaultdict(list)
    for f in TRIPLES:
        u,r,n=[figures[str(i)]for i in f]
        error=SCALE*(panel_values(u)+panel_values(r)+10*panel_values(n))
        need(error<=RANGE_ERROR,'scale control')
        for name in u['order']:
            for j,x in enumerate(u['domain']):
                utility,rate,nmse=[p['series'][name]['y'][j]for p in (u,r,n)]
                d=utility-rate+10*nmse
                rec=dict(panel=f[0],tag=name,x=x,utility=utility,rate=rate,nmse=nmse,
                         residual=d,tolerance=error,passes=abs(d)<=error)
                out.append(rec)
                if f[0]==14 or f[0]==3 and x==30:
                    joint[orientation(name,x)].append(rec)
    links=[]
    for (bs,ris),rows in joint.items():
        for left,right in combinations(rows,2):
            ix=lambda r:[r['panel'],r['tag'],r['x']]
            residual=[right[v]-left[v]for v in QUANTITIES]
            links.append(dict(bs=bs,ris=ris,a=ix(left),b=ix(right),difference=residual))
    return out,links

def trade(panel,weights):
    # For a common feasible set, a global weighted optimum must dominate
    # the other observed candidates in that same family at its own weight.
    results={}
    ex=abs(panel['domain'][1]-panel['domain'][0])*SCALE
    ey=panel_values(panel)*SCALE
    for tag in TRADE:
        q=panel['series'][tag]
        x,y=q['x'],q['y']
        checks=[];best={}
        for rho in weights:
            values=[r-rho*e for r,e in zip(y,x,strict=True)]
            j=max(range(len(values)),key=values.__getitem__)
            best[rho]=(values,j)
        for i in range(len(x)):
            gaps={}
            for rho in weights:
                values,j=best[rho]
                gaps[rho]=(values[j]-values[i])-2*(ey+rho*ex)
            ok=[rho for rho in weights if gaps[rho]<=0]
            dominated=[j for j in range(len(x))if x[j]+2*ex<x[i] and y[j]-2*ey>y[i]]
            checks.append(dict(vertex=i,compatible=ok,minimum_adjusted_gap=min(gaps.values()),dominated=dominated))
        results[tag]=dict(vertices=len(x),absent=len(weights)-len(x),unsupported=sum(not v['compatible']for v in checks),
                          dominated=sum(bool(v['dominated'])for v in checks),tests=checks)
    return results


def report(src,plan):
    figures=checked(src)
    need([tuple(v['source_figures'])for v in plan]==[*TRIPLES,(17,)],'families')
    for group in plan[:-1]:
        f=str(group['source_figures'][0])
        x=figures[f]['domain']
        cases=group['original_case_settings']
        need([c['point']for c in cases]==x*(5 if f=='14'else 1),'plan coordinates')
        need(all(c['rho']==10 for c in cases),'constant weight')
    weights=[row['point']for row in plan[-1]['original_case_settings']]
    need(weights==[i/10 for i in range(1,10)]+list(range(1,10))+list(range(10,100,10))+list(range(100,1001,100)),'weight grid')
    rows,links=triples(figures)
    boundary=trade(figures['17'],weights)
    counts=[dict(first=f,n=sum(t['panel']==f for t in rows),
                 misses=sum(t['panel']==f and not t['passes']for t in rows),
                 max_gap=max(abs(t['residual'])for t in rows if t['panel']==f))for f,_,_ in TRIPLES]
    return dict(objective=rows,totals=counts,intersections=links,tradeoff=boundary,
                weights=weights,score_at_ten={tag:dict(value=max(r-10*e for e,r in zip(q['x'],q['y'],strict=True)),
                power_panel=figures['3']['series'][tag]['y'][2])for tag,q in figures['17']['series'].items()})


def replay():
    return report(read(HERE/'readings.json'),read(HERE.parents[3]/'coverage/isac-plan.json'))


if __name__=='__main__':
    q=replay()
    need(q==read(HERE/'relationships.json'),'results')
    for item in q['totals']:print(item)
    for tag,v in q['tradeoff'].items():print(tag,v['vertices'],v['unsupported'])

