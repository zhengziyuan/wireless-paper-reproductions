"""Compare the new endpoints with the frozen same-channel winners.

Every eligible offer is evaluated again at its receiving power and weight.
These are alternative outcomes, not changes to the published main figures.
"""
import csv
import io
import math
from collections import defaultdict
import numpy as np
from gather import (PARENT,layout,read,prep,mask,core_metrics,need,check_geometry,
                    FLOOR,GRAZING,TOL,MEASURES)
from grazing import selected
from joint_status import pool
from channels import NOISE
from plan import GROUPS
from transfer_audit import same,compare,estimate
from model import TINY

SCORES = ('utility','rate','nmse')
GAIN = 1.e-7
TIE = 1.e-9
FILES = ('offers.csv','exchanges.csv','figure_comparison.csv')
COLUMNS = ('id','seed','old_source','extra_id','exponent','rho','scale','old_cosine',
           'old_utility','old_rate','old_nmse',*MEASURES[1:],'minimum_cosine',
           'target_1','target_2','residual','passed','gain')


def table(rows,columns=None):
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=columns or list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def read_csv(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def incumbents(source,selection):
    """Check the 39,000 archived labels against the original candidate maximum."""
    ps=layout()[0]
    labels=selected(selection)
    settings=read_csv(selection/'settings.csv')
    need(len(settings)==390,'all receiving settings')
    runs={}
    powers={}
    for i in range(390):
        item=read((source/'results' if source==PARENT else source)/f'run-{i:03d}.json')
        rows=list(csv.DictReader(io.StringIO(item['csv'])))
        z={k:np.array([float(r[k]) for r in rows]) for k in ('id','minimum_cosine',*MEASURES)}
        need(len(rows)==100 and (z['id']==i).all() and
             np.array_equal(z['seed'],np.arange(1,101)),'local order')
        z['seed']=z['seed'].astype(int)
        check_geometry(z)
        same(z['utility'],z['rate']-ps[i].rho*z['nmse'])
        runs[i]=z
        if item['powers']:
            powers[i]=np.asarray(item['powers'],float)
    _,best,_,_=pool(runs,powers)
    ref={}
    for i,p in enumerate(ps[:390]):
        data={k:np.empty(100) for k in (*SCORES,'minimum_cosine')}
        for j in np.unique(labels[i]):
            other=ps[j]
            need(p.contains(other),'old source compatible')
            idx=labels[i]==j
            scale=p.power/other.power
            z=runs[j]
            if p.dbm==other.dbm:
                rate=z['rate'][idx]
            else:
                s=powers[j][idx]
                rate=np.log2(1.+s[:,1:3]*scale/(NOISE+s[:,3:5]*scale)).sum(1)
            data['rate'][idx]=rate
            data['nmse'][idx]=z['nmse'][idx]
            data['minimum_cosine'][idx]=z['minimum_cosine'][idx]
            need(min(z['overlap'][idx]*scale)>FLOOR,'main overlap')
        data['utility']=data['rate']-p.rho*data['nmse']
        same(data['utility'],best[i]['utility'])
        data.update(source=labels[i])
        check=settings[i]
        need(int(check['id'])==i and float(check['rho'])==p.rho,'main settings')
        for k in SCORES:
            same(estimate(data[k]),[float(check[k]),float(check[k+'_se'])])
        ref[i]=data
    return ref


def candidate(row,metrics):
    """Signal split and unscaled pattern for an independent power check."""
    x,state=prep(row)
    w,t,r=state
    cache=x.channels(r[None])
    f=x.field(cache,t[None])[0]
    actual=abs(f.conj().T@w)**2
    user=actual[:x.k].copy()
    signal=np.diag(user).copy()
    np.fill_diagonal(user,0.)
    power=actual[x.k:].sum(1)
    a=power@x.desired
    b=power@power
    same(1.-a*a/(b*x.energy),metrics['after_nmse'])
    need(abs(a-metrics['after_overlap'])<=1.e-6*a,'physical target check')
    return dict(id=row['id'],seed=row['seed'],state=state,
                sig=signal,inter=user.sum(1),square=b,metric=metrics,
                stats=dict(id=row['id'],seed=row['seed'],chosen=row['chosen'],tested=0,
                           rejected=0,above_main=0,picked=0,picked_and_passed=0))


def offers(p,old,bank):
    """Evaluate all admissible sources on the destination channels in one batch."""
    ps=layout()[0]
    options=[q for q in bank if p.contains(ps[q['id']])]
    if not options:
        return {}
    ratios=np.array([p.power/ps[q['id']].power for q in options])
    x=p.active([q['seed'] for q in options])
    w,t,r=[np.stack(z) for z in zip(*(q['state'] for q in options),strict=True)]
    w*=np.sqrt(ratios)[:,None,None]
    d=core_metrics(x.seed,x.diagnostics(w,t,r))
    c=np.min(abs(mask(x.channels(r))),axis=1)
    need((c>GRAZING).all(),'smooth offers')
    ok=(d['overlap']>FLOOR)&(d['inv']>0.)
    if ok.any():
        check_geometry({k:v[ok] for k,v in d.items()})
    result=defaultdict(list)
    for index,(q,ratio) in enumerate(zip(options,ratios,strict=True)):
        m=q['metric']
        stats=q['stats']
        stats['tested']+=1
        seed=q['seed']
        need(q['seed']==int(x.seed[index]),'same draw')
        # Recompute from the original signal and interference terms, with
        # unscaled noise. Also check the numerator and denominator guards.
        rate=float(np.sum(np.log1p(q['sig']*ratio/(NOISE+ratio*q['inter'])))/math.log(2.))
        nmse=m['after_nmse']
        expected=rate-p.rho*nmse
        direct={k:float(d[k][index]) for k in MEASURES[1:]}
        same([rate,nmse,expected],[direct[k] for k in ('rate','nmse','utility')])
        power=m['after_overlap']*ratio
        need(abs(power-direct['overlap'])<=2.e-6*power,'scaled profile')
        if not (ok[index] and power>FLOOR and q['square']*ratio**2>TINY
                and m['after_decimal_overlap']*ratio>FLOOR):
            stats['rejected']+=1
            continue
        gain=direct['utility']-old['utility'][seed-1]
        if gain<=GAIN:
            continue
        stats['above_main']+=1
        residual=max(direct[k] for k in MEASURES[-3:])
        result[seed].append(dict(extra_id=q['id'],scale=float(ratio),
             minimum_cosine=float(c[index]),**direct,residual=residual,passed=int(residual<=TOL),
             target_1=float(m['after_target_1']*ratio),target_2=float(m['after_target_2']*ratio),
             gain=float(gain)))
    return result


def compare_grid(before,bank):
    """Keep the published winner unless the extra gain exceeds GAIN."""
    changed=[]
    stats={(z['id'],z['seed']):z['stats'] for z in bank}
    points=layout()[0]
    for i,p in enumerate(points[:390]):
        old=before[i]
        alternatives=offers(p,old,bank)
        for seed in sorted(alternatives):
            options=alternatives[seed]
            high=max(q['utility'] for q in options)
            top=min((q for q in options if high-q['utility']<=TIE),key=lambda q:q['extra_id'])
            a=stats[top['extra_id'],seed]
            a['picked']+=1
            a['picked_and_passed']+=top['passed']
            idx=seed-1
            prior={'old_'+k:float(old[k][idx]) for k in SCORES}
            changed.append(dict(id=i,seed=seed,old_source=int(old['source'][idx]),
                  exponent=p.b,rho=p.rho,old_cosine=float(old['minimum_cosine'][idx]),**prior,**top))
    return changed


def panels(folder,old,changes):
    """Assemble the same chart axes, retaining x=NMSE for the weight sweep."""
    new={i:{k:z[k].copy() for k in SCORES} for i,z in old.items()}
    events=defaultdict(list)
    for a in changes:
        i=a['id']
        events[i].append(a)
        for k in SCORES:
            new[i][k][a['seed']-1]=a[k]
    points,labels=layout()
    values=[]
    seen=set()
    aggregates={}
    for r in read_csv(folder/'coordinates.csv'):
        axis=r['axis']
        fig=int(r['figure'])
        scheme=r['scheme']
        coordinate=float(r['coordinate'])
        i=int(r['id'])
        metric=r['quantity']
        p=points[i]
        trade=fig==17
        need(labels[axis,coordinate,scheme]==i and float(r['rho'])==p.rho,'physical chart axis')
        need(fig in GROUPS[axis][0] and
             metric==('rate' if trade else SCORES[GROUPS[axis][0].index(fig)]),'chart response')
        entry=fig,scheme,coordinate
        need(entry not in seen and int(r['channels'])==100,'chart sample count')
        seen.add(entry)
        def samples(z):
            return dict(x=z['nmse'] if trade else np.full(100,coordinate),
                        y=z[metric],utility=z['utility'])
        pair=samples(old[i]),samples(new[i])
        row=dict(figure=fig,axis=axis,coordinate=coordinate,scheme=scheme,id=i,rho=p.rho,
                 quantity=metric,channels=100,replacements=len(events[i]),
                 passed_replacements=sum(a['passed'] for a in events[i]),
                 grazing_replaced=sum(a['old_cosine']<=GRAZING for a in events[i]))
        for k,v in pair[0].items():
            revised=pair[1][k]
            same(estimate(v),[float(r[k]),float(r[k+'_se'])])
            dx,se=estimate(revised-v)
            row['main_'+k]=float(r[k])
            row['extra_'+k]=float(np.mean(revised))
            row['delta_'+k]=dx
            row['paired_se_'+k]=se
            same(dx,row['extra_'+k]-row['main_'+k])
        values.append(row)
        info=aggregates.setdefault(str(fig),dict(points=0,affected=0,peak_abs_x=0.,peak_abs_y=0.,
                                             peak_mean_utility_gain=0.))
        info['points']+=1
        info['affected']+=int(row['replacements']>0)
        for k in ('x','y'):
            info['peak_abs_'+k]=max(info['peak_abs_'+k],abs(row['delta_'+k]))
        info['peak_mean_utility_gain']=max(info['peak_mean_utility_gain'],row['delta_utility'])
    need(len(values)==706 and set(map(int,aggregates))==set(range(2,18)),'sixteen panels')
    return values,aggregates


def summary(offers,changed,figures):
    counts={k:sum(r[k] for r in offers) for k in ('tested','rejected','above_main','picked')}
    need(counts['picked']==len(changed),'one winner for each replaced input')
    return dict(main=39000,threshold=GAIN,tie=TIE,offered=len(offers),**counts,
        used_sources=sum(r['picked']>0 for r in offers),
        distinct_settings=len({c['id'] for c in changed}),
        own_setting=sum(c['id']==c['extra_id'] for c in changed),
        new_passed=sum(c['passed'] for c in changed),
        new_missed=sum(1-c['passed'] for c in changed),
        main_grazing_replaced=sum(c['old_cosine']<=GRAZING for c in changed),
        new_zero_exponent=sum(c['exponent']==0 for c in changed),
        new_weak=sum(c['overlap']<1.e-10 for c in changed),
        new_dark=sum(int(min(c['target_1'],c['target_2'])==0.) for c in changed),
        counts_plotted=sum(v['affected'] for v in figures.values()),
        largest_gain=max((a['gain'] for a in changed),default=0.),
        panels=figures)


def calculate(after,metrics,source,selection):
    old=incumbents(source,selection)
    bank=[candidate(r,m) for r,m in zip(after,metrics,strict=True) if r['chosen']!='original']
    changes=compare_grid(old,bank)
    rows,figures=panels(selection,old,changes)
    counts=[q['stats'] for q in bank]
    stats=summary(counts,changes,figures)
    columns=('id','seed','chosen','tested','rejected','above_main','picked','picked_and_passed')
    return dict(summary=stats,offers=table(counts,columns),
                exchanges=table(changes,COLUMNS),figure_comparison=table(rows))


def validate_dir(folder,after,metrics,source,selection):
    """Audit the physical search and independently replay its scalar comparisons."""
    actual=calculate(after,metrics,source,selection)
    compare(actual['summary'],read(folder/'challenge.json'))
    for name in FILES:
        saved=read_csv(folder/name)
        fresh=list(csv.DictReader(io.StringIO(actual[name[:-4]])))
        for a,b in zip(saved,fresh,strict=True):
            need(a.keys()==b.keys(),'alternative columns')
            for key,v in a.items():
                if key in ('chosen','scheme','quantity','axis'):
                    need(v==b[key],'text column')
                elif key in ('target_1','target_2','inv','overlap'):
                    need(abs(float(v)-float(b[key]))<=2.e-6*abs(float(v)),'small target')
                else:
                    same(float(v),float(b[key]),1.e-8)
    from contrast_check import audit
    audit(folder,source,selection,after,metrics)
    return actual['summary']['picked']
