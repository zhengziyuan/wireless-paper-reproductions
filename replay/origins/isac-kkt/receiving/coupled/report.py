"""Paired outcomes over all 100 draws of each receiver setting."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import numpy as np
from xml.etree import ElementTree

from records import (SIZE,N,HERE,CONFIG,ledger,ordinary,csv_rows,read,require,key,write_new,
                     METRICS,INDEPENDENT)
from actual import GAIN,LIMIT,PROBE
from comparison import joint_data,metrics,coordinates,overlap_seven,bank,close
from linear_check import LEVEL,RADIUS
from simultaneous import TIE
from angle_review import encode,table
from plots import diagrams


def sensitivity(rows,trials,chosen,root=HERE):
    """Use the exact same joint alternatives with the smaller score threshold."""
    data = [r.copy() for r in rows]
    extended = dict(chosen)
    states = bank(root/'small')
    additional = {key(t):t for t in csv_rows(root/'small/remaining.csv')}
    needed = {key(t) for t in trials if t['physical'] and TIE<t['gain']<=GAIN and
              t['side']<=LIMIT and max(t['micro'],t['tick'])<=PROBE and key(t) not in chosen}
    require(states.keys()==additional.keys()==needed,'all sub-threshold controls')
    for t in trials:
        pair = key(t)
        if pair not in needed:
            continue
        r = data[int(t['index'])]
        f = additional[pair]
        require(int(f['index'])==t['index'] and close(f['gain'],t['gain'],1.e-10),'sensitivity agreement')
        r.update(chosen=1,source=4,out_lo=float(f['low']),out_hi=float(f['high']))
        extended[pair] = t
    return data,extended


def updates(rows,values):
    result = []
    for t in rows:
        if not t['chosen']:
            continue
        pair = key(t)
        r = values[pair]
        old = ledger()[pair][1]
        item = dict(index=int(t['index']),id=pair[0],seed=pair[1],source=int(t['source']),
                    b=int(t['b']),rho=CONFIG[pair[0]][5])
        for field in METRICS:
            a,b = float(old[field]),r[field]
            item['before_'+field] = a
            item[field] = b
            item['delta_'+field] = b-a
        item.update(ordinary=r['ordinary'],side=r['side'],micro=r['micro'],tick=r['tick'],
                    step=r['length'],margin=r['margin'],lower=t['updated_lo'],upper=t['updated_hi'],
                    after_lower=t['out_lo'],after_upper=t['out_hi'])
        require(item['delta_utility']>(TIE if item['source']==4 else GAIN) and
                item['step']<=RADIUS and item['side']<=LIMIT and
                max(item['micro'],item['tick'])<=PROBE,'accepted paired record')
        result.append(item)
    return result


def limits(rows):
    return dict(rows=len(rows),before_below=sum(t['updated_hi']<LEVEL for t in rows),
                before_above=sum(t['updated_lo']>=LEVEL for t in rows),
                before_open=sum(t['updated_lo']<LEVEL<=t['updated_hi'] for t in rows),
                after_below=sum(t['out_hi']<LEVEL for t in rows),
                after_above=sum(t['out_lo']>=LEVEL for t in rows),
                after_open=sum(t['out_lo']<LEVEL<=t['out_hi'] for t in rows),
                max_width=max(t['updated_hi']-t['updated_lo'] for t in rows),
                max_after=max(t['out_hi'] for t in rows),
                max_after_width=max(t['out_hi']-t['out_lo'] for t in rows))


def effects(settings,points,selected):
    best = max(settings,key=lambda t:t['delta_utility'])
    by_id = {p['id'] for p in points}
    figures = {}
    for j in range(2,18):
        plotted = [t for t in points if t['figure']==j]
        changed = [t for t in plotted if t['adopted']]
        v = max(plotted,key=lambda t:abs(t['delta_y']))
        figures[str(j)] = dict(points=len(plotted),changed=len(changed),quantity=v['quantity'],
                               id=v['id'],delta_at_largest_abs_y=v['delta_y'],paired_se=v['delta_y_se'])
    return dict(samples=39000,columns=len(settings),displayed=len(by_id),
                changed_settings=sum(t['adopted']>0 for t in settings),
                changed_points=sum(t['adopted']>0 for t in points),figures=figures,
                changes=len(selected),source=dict(Counter(str(t['source']) for t in selected)),
                b=dict(Counter(str(t['b']) for t in selected)),by_group=dict(Counter(
                    str(CONFIG[t['id']][7]>=0) for t in selected)),
                over_probe=sum(t['delta_utility']>PROBE for t in selected),
                material_up={k:sum(t['delta_'+k]>GAIN for t in selected) for k in METRICS},
                material_down={k:sum(t['delta_'+k]<-GAIN for t in selected) for k in METRICS},
                ordinary_passes_before=sum(t['ordinary_before'] for t in settings),
                ordinary_passes_after=sum(t['ordinary_after'] for t in settings),
                mean_by_setting={k:sum(t['delta_'+k] for t in settings)/len(settings) for k in METRICS},
                peak_id=best['id'],peak_mean=best['delta_utility'],peak_se=best['delta_utility_se'],
                up={k:sum(t[k+'_up'] for t in settings) for k in METRICS},
                down={k:sum(t[k+'_down'] for t in settings) for k in METRICS},
                minimum={k:min(t[k] for t in selected) for k in ('delta_utility','margin','ordinary')},
                maximum={k:max(t[k] for t in selected) for k in ('delta_utility','step','side','micro','tick','after_upper')})


def angular(rows):
    return dict(n=len(rows),ordinary=sum(t['ordinary']<=LIMIT for t in rows),
                checked=sum(t['aligned'] for t in rows),passed=sum(t['before_clear'] for t in rows),
                incoming_score_error=max(t['err'] for t in rows),sign_changes=sum(t['shift'] for t in rows),
                weak=sum(t['refined']<1.e-10 for t in rows),
                nominal=14*len(rows),valid=sum(t['admissible'] for t in rows),normal=sum(t['normal'] for t in rows),
                no_valid=sum(t['admissible']==0 for t in rows),improved=sum(t['gain']>GAIN for t in rows),
                above_probe=sum(t['gain']>PROBE for t in rows),peak=max(t['gain'] for t in rows),
                worsen_stop=sum(t['gain']>GAIN and t['trial_side']>LIMIT for t in rows),
                linear=limits(rows))



def nesting(choices):
    """Necessary pointwise comparisons, never a claim of global optimality."""
    z = np.empty((390,3,100))
    for pair,(_,ref) in ledger().items():
        i,j = pair
        v = choices.get(pair,ref)
        z[i,:,j-1] = [float(v[k]) for k in METRICS]
    totals = {k:dict(n=0,above_1e_7=0,worst=0.,i=None,j=None,seed=None)
              for k in ('angular','power','weight')}
    for i,p in enumerate(CONFIG):
        for j,q in enumerate(CONFIG):
            if (i==j or p[:4]!=q[:4] or p[8]!=q[8] or (p[7]<0)!=(q[7]<0)
                    or p[6]<q[6] or p[7]<q[7]):
                continue
            a,r,e = z[i]
            b,t,f = z[j]
            if p[5]==q[5] and p[4]>=q[4]:
                mode = 'power' if p[4]>q[4] else 'angular'
                gap = b-a
            elif p[4]==q[4] and p[5]>q[5] and p[6:8]==q[6:8]:
                mode = 'weight'
                gap = np.maximum(t-p[5]*f-a,r-q[5]*e-b)
            else:
                continue
            group = totals[mode]
            group['n'] += len(gap)
            group['above_1e_7'] += int((gap>GAIN).sum())
            u = int(np.argmax(gap))
            if gap[u]>group['worst']:
                group.update(worst=gap[u],i=i,j=j,seed=1+u)
    require([v['n'] for v in totals.values()]==[112800,51200,399600],'matched sweep comparisons')
    return totals


def generate(root=HERE,extra=None,joint=None):
    records,history,retry,trials,scores,controls = joint_data(root,extra,joint)
    loose,alternate = sensitivity(records,trials,scores,root)
    data = metrics(records,scores)
    low = metrics(loose,alternate)
    points = coordinates(data)
    sensitivity_points = coordinates(low)
    selected = updates(records,scores)
    selected_all = updates(loose,alternate)
    primary = records[:SIZE]
    others = records[SIZE:]
    require(len(set(key(t) for t in selected))==len(scores)==sum(t['adopted'] for t in data),
            'draw count by setting')
    require(all(t['out_hi']>=t['out_lo']>=0. for t in loose),'post-correction intervals')
    figures = diagrams(points)
    for f,v in figures.items():
        require(ElementTree.fromstring(v).tag.endswith('svg') and len(v)<880000,f)
    report = dict(population=39000,exceptions=angular(primary),controls=angular(others),
            nested=dict(frozen=nesting({}),main=nesting(scores),sensitivity=nesting(alternate)),
            linear_open_first=sum(t['lo']<LEVEL<=t['hi'] for t in records),
            first=dict(attempts=len(history),winner=sum(t['adopted'] for t in primary),
                       failures=sum(t['attempts']>0 and not t['adopted'] for t in primary),
                       stops=dict(Counter(t['reason'] for t in history))),
            second=dict(tests=sum(t['extended'] for t in primary),attempts=len(retry),
                        winner=sum(t['extended'] and t['chosen'] for t in primary),
                        reused=sum(t['reused'] for t in trials)),
            joint=dict(challenged=len(trials),changed=sum(t['chosen'] for t in trials),
                       clear=sum(t['clear'] for t in trials),steps=dict(Counter(str(int(t['steps'])) for t in trials)),
                       actual_stop=sum(t['side']<=LIMIT and max(t['micro'],t['tick'])<=PROBE for t in trials)),
            main=effects(data,points,selected),sensitivity=effects(low,sensitivity_points,selected_all),
            sensitivity_certificates=limits(loose[:SIZE]),charts=sorted(figures))
    files = {'settings.csv':table(data),'coordinates.csv':table(points),
             'selected.csv':table(selected),'seven.csv':table(overlap_seven(records,scores,controls)),
             'small/settings.csv':table(low),'small/coordinates.csv':table(sensitivity_points),
             'small/additional.csv':table([r for r in selected_all if r['source']==4]),
             'summary.json':encode(report),**figures}
    return report,files


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--source',type=Path,default=HERE)
    cli.add_argument('--extra',type=Path)
    cli.add_argument('--joint',type=Path)
    a = cli.parse_args()
    stats,files = generate(a.source,a.extra,a.joint)
    write_new(a.output,files)
    print(encode(stats).decode(),end='')
