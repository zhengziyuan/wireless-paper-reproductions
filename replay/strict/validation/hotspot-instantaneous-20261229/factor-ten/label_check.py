"""Source-only identities, independent of the simulated channel law."""
from pathlib import Path
import math,json

BASE=Path(__file__).resolve().parent
METHODS=('NoRIS','RandRIS','AO20','TwoStage','AO100')

def need(x,message):
    if not x:raise ValueError(message)


def gap(first,radius,second,error):
    need(min(first,second,radius,error)>=0,'rates and intervals')
    v=abs(first-second)-radius-error
    return dict(left=first,left_allowance=radius,right=second,right_allowance=error,
                separation=v,disjoint=v>1.e-12)


def compare(rates,ref):
    m=ref['readings']
    link={}
    for key in ('7a','7b'):
        t=rates[key]
        need(all(t[v]==m[key][v] for v in ('file_db','caption_db','means')),'same legend')
        need({t['file_db'],t['caption_db']}=={10,20} and len(t['means'])==4,'labels')
        link[key]={}
        for mode in ('file','caption'):
            db=t[mode+'_db']
            panel='4a' if db==10 else '4b'
            v=m[panel]
            need(v['x']==list(range(1,7))and len(v['values'])==5,'user counts')
            checks={}
            for name,line in zip(METHODS,v['values'],strict=True):
                # The stopped AO curve has no exact counterpart in Figure 4.
                # Keep both fixed prefixes as sensitivity checks.
                j=dict(NoRIS=0,RandRIS=1,AO20=2,AO100=2,TwoStage=3)[name]
                checks[name]=gap(6*t['means'][j],6*.005,line[-1],v['four_pixel_increment'])
            link[key][mode]=dict(db=db,panel=panel,tests=checks,
                  compatible=sum(not checks[k]['disjoint'] for k in ('NoRIS','RandRIS','TwoStage')))
    bars={}
    q=m['6']
    need(q['x']==list(range(1,7)),'bar labels')
    for j,name in enumerate(METHODS):
        need(len(q['values'][j])==6,'user means')
        center=math.fsum(q['values'][j])
        tolerance=6*4*5.5/463
        total=m['4b']['values'][j][-1]
        r=m['4b']['four_pixel_increment']
        label=6*q['legend'][j]
        bars[name]=dict(to_legend=gap(center,tolerance,label,.03),
            to_total=gap(center,tolerance,total,r),legend_to_total=gap(label,.03,total,r))
    complete={mode:sum(v[mode]['compatible'] for v in link.values()) for mode in ('file','caption')}
    return dict(exact_methods=['NoRIS','RandRIS','TwoStage'],prefix_controls=['AO20','AO100'],
        comparisons=6,consistent=complete,per_user=link,bars=bars)


def replay():
    def get(p):return json.loads(p.read_bytes())
    v=compare(get(BASE.parent/'user-readings.json'),get(BASE.parent/'reference.json'))
    need(v==get(BASE/'labels.json'),'source comparisons')
    return v

if __name__=='__main__':
    a=replay()
    print(a['consistent'])
    print('Bar-sum intervals separated from 4b',[k for k,v in a['bars'].items()if v['to_total']['disjoint']])
