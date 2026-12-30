"""Same nominal setting on the 8a Rician and 9 aperture axes."""
from pathlib import Path
import json
import math

def need_v(q,reason):
    if not q:raise ValueError(reason)

def meet(trials,settings,chapter,sweep,bounds):
    source=settings['reported'].copy()
    source['subsurface_element_count']=28000
    linked=chapter['reported'].copy()
    linked['kappa_satellite_db']=12
    need_v(source==linked and (source['U'],source['K'])==(6,10),'shared 8a inputs')
    base=settings['tuned_not_reported']
    extend=chapter['tuned_not_reported'].copy()
    for k in ('solver','solver_options'):extend.pop(k,None)
    need_v(base==extend and base['monte_carlo_realizations']==1000,'algorithm settings')
    axis=sweep['axes']['8a']['points'][4]
    edge=bounds['report']['figures']['12'][-1]
    need_v((axis['U'],axis['db'],axis['infeasible'],edge['elements'])==(6,12,0,28000),'axis point')
    keys=sweep['order']
    need_v(keys==trials['targets'],'method names')
    panels={}
    for m in keys:
        a=axis['methods'][m];b=edge['methods'][m]
        need_v(a['ceiling']==b['ceiling'] and a['outside'] and b['outside'],'bound link')
        margin=abs(a['reading']-b['reading'])-a['allowance']-b['allowance']
        item=dict(fig8a=a,fig9=b,separation_after_allowances=margin,disjoint=margin>0)
        for l in ('py','mt'):
            q=trials[l]['series'][-1]
            r=q['curves'][m]
            need_v(q['completed']==1000 and q['elements']==28000 and b['reading']==r['reading'],'last setting')
            if l=='py':need_v(r['mean']<=b['ceiling']+1.e-8,'actual bound')
            gap=r['mean']-a['reading']
            item[l]=dict(mean=r['mean'],se=r['se'],residual=gap,overlap=abs(gap)<=a['allowance'])
        panels[m]=item
    return dict(users=6,db=12,elements=28000,returned_per_language=1000,fresh_solves=0,methods=panels,
                distinct_readings=[k for k,q in panels.items() if q['disjoint']],
                matches={l:sum(y[l]['overlap']for y in panels.values()) for l in ('py','mt')})


def replay():
    here=Path(__file__).resolve().parent
    base=here.parent.parent/'hotspot-instantaneous-20261229'
    def load(p):return json.loads(p.read_bytes())
    result=meet(load(here/'summary.json'),load(here.parent/'setup.json'),load(base/'configuration.json'),
                load(base/'axes/results.json'),load(base/'bounds.json'))
    need_v(result==load(here/'shared12.json'),'shared point report')
    return result

if __name__=='__main__':
    q=replay()
    print('Fig. 8a / Fig. 9',q['matches'],q['distinct_readings'])
