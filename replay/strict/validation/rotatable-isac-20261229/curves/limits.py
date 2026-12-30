"""Independent replay of fixed-orientation bounds and the labelled chart comparisons."""
from pathlib import Path
import argparse
import json
import numpy as np
from banks import joined,prepare,export_check
from fixed_sensing import SETTINGS,rerun
from relationships import read,report,orientation,panel_values,SCALE
from paper_axes import need

HERE=Path(__file__).resolve().parent


def limit_table(limits):
    need(len(limits)==8,'array population')
    data={}
    for v,key in zip(limits,SETTINGS,strict=True):
        need((v['rows'],v['cols'],v['exponent'])==key and v['gap']<1e-6,'array shape')
        rerun(v)
        data[key]=v['lower']
    return data


def check_orientation(row,case):
    tag=row['tag']
    bs,ris=orientation(tag,row['x'])
    if row['panel']==14:
        info=case['rotation_legend']
        a=case['point']; b=info['other_fixed_half_width_deg']
        if info['swept_array']=='RIS':a,b=b,a
        need(bs==a and (ris==b or (ris is None and b==90)),'rotation axes')
    need(row['x']==case['point'] and case['rho']==10,'chart setting')
    return bs,ris


def compare(source,plan,entries,limits):
    tables=limit_table(limits)
    populations=joined(entries,plan)
    panels=source['figures']
    rows=report(source,plan)['objective']
    fixed=[]
    masked=[]
    mapping={t['source_figures'][0]:t['original_case_settings'] for t in plan}
    for row in rows:
        f=row['panel']
        j=panels[str(f)]['domain'].index(row['x'])
        tag=row['tag']
        if f==14:
            labels=['BS/90','BS/45','BS/0','RIS/45','RIS/0']
            j+=11*(0 if tag=='BS/no RIS' else labels.index(tag))
        case=mapping[f][j]
        bs,ris=check_orientation(row,case)
        if bs!=0:continue
        key=(*case['bs_shape'],case['b'])
        t=populations[(*key,case['K'])]
        r=tables[key]
        a,b,c=[SCALE*panel_values(panels[str(i)])for i in case['figures']]
        id=dict(first=f,x=row['x'],tag=tag,index=j)
        if ris is None:
            # Removing the RIS-user paths sets the reflected communication
            # field to zero. The sensing branch need not follow suit.
            upper=t['bounds'][case['power']]
            fixed.append(dict(**id,nmse=row['nmse'],rate=row['rate'],utility=row['utility'],
                           rate_upper=upper,rate_excess=row['rate']-upper-b,
                           bridge_off_min=r,bridge_off_shortfall=r-row['nmse']-c,
                           bridge_off_utility_excess=row['utility']-(upper-10*r)-a,
                           ris_fixed_min=r*t['both_fixed'],ris_free_min=r*t['fixed_bs']))
        else:
            floor=r*t['both_fixed' if ris==0 else 'fixed_bs']
            masked.append(dict(**id,nmse=row['nmse'],lower=floor,shortfall=floor-row['nmse']-c))
    boundary=[]
    for tag in ('Fix+Rot','Fix+Fix'):
        c=mapping[17][0]
        key=(*c['bs_shape'],c['b'])
        rate=populations[(*key,c['K'])]
        floor=tables[key]*rate['both_fixed' if tag=='Fix+Fix' else 'fixed_bs']
        errors=panels['17']['series'][tag]['x']
        allowed=SCALE*float(abs(np.diff(panels['17']['domain'])[0]))
        boundary.append(dict(tag=tag,count=len(errors),lower=floor,smallest=min(errors),
                        misses=sum(t+allowed<floor for t in errors)))
    need(len(fixed)==21 and all(v['index']==0 for v in fixed if v['first']==14),'No-RIS scope')
    return dict(fixed=fixed,masked=masked,boundary=boundary,
                below_minimum=sum(v['bridge_off_shortfall']>0 for v in fixed),
                other_exclusions=sum(v['shortfall']>0 for v in masked),
                above_rate=sum(v['rate_excess']>0 for v in fixed),
                above_utility=sum(v['bridge_off_utility_excess']>0 for v in fixed))


def same(a,b):
    if isinstance(a,dict):
        need(set(a)==set(b),'record keys')
        for k,v in a.items():same(v,b[k])
    elif isinstance(a,list):
        need(len(a)==len(b),'record size')
        for u,v in zip(a,b,strict=True):same(u,v)
    elif isinstance(a,float):
        need(abs(a-b)<1.e-9,'numeric agreement')
    else:need(a==b,'exact agreement')


def replay(file=None):
    plan=read(HERE.parents[3]/'coverage/isac-plan.json')
    source=read(HERE/'readings.json')
    limits=read(HERE/'witnesses.json')
    banks=read(HERE/'arrays.json')
    entries,parts=prepare(plan)
    same(entries,banks['entries'])
    estimates=compare(source,plan,entries,limits)
    same(estimates,read(HERE/'limits.json'))
    print('Bridge off, below fixed BS sensing limit',estimates['below_minimum'],'of',len(estimates['fixed']))
    if file is not None:export_check(file,parts,limits)
    return estimates


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mat',type=Path)
    replay(parser.parse_args().mat)
