"""Replay the Rician-factor and user-count scans from per-geometry results."""
import statistics
from pathlib import Path
import json
import math
import numpy as np
from power import METHODS

HERE = Path(__file__).resolve().parent
COUNT = {7: 1100, 8: 1100, 11: 1200}
HISTORICAL = {7: 234, 8: 709, 11: 310}
LANGUAGES = ['python', 'matlab']
NEW = ('coords','stop_misses','objective_error','boundary_error','min_slack','min_increase',
       'saved_fails','gaps','violations','gap_ratio','primal_ratio','power_error','leak_error',
       'sample_error','mean_error','max_position_difference','fixed_excess','fixed_cap',
       'fixed_longest','fixed_steps','fixed_complementarity','fixed_decrease')


def check(flag, text):
    if not flag:
        raise ValueError(text)


def condition(f, slot):
    if f == 7 or f == 8:
        n = 6 if f == 7 else 4
        db = 5*slot-20
        return n, n-1, db, 10.**(db/10)
    if f == 11:
        n, m = (6, slot+1) if slot < 5 else (8, slot-4)
        return n, m, m, 100.
    raise ValueError('unknown scan')


def decode(row):
    i, pair, cross, recovered, diagnostic, pos = row
    check(type(i) is int and type(recovered) is bool,'index')
    check(len(pair)==10 and len(cross)==5,'methods')
    check(all(math.isfinite(x) and x >= 0 for x in pair + cross),'sample results')
    for j in range(5):
        check(abs(pair[j]-pair[j+5]) <= cross[j]+1e-10, 'reported draw maximum')
    if diagnostic is not None:
        check(len(diagnostic)==len(NEW),'numerical fields')
        diagnostic = dict(zip(NEW, diagnostic))
    return i, np.asarray(pair).reshape(2,5), cross, recovered, diagnostic, pos


def verify_new(d, pos, n):
    x = np.array(pos)
    check(x.shape==(2,2,n,2) and np.isfinite(x).all(), 'two lanes and both terminal designs')
    check(np.max(abs(x[0]-x[1])) == d['max_position_difference'], 'cross-language positions')
    # Same factorization and A=2 box as the production configuration.
    check(np.max(abs(x) - np.array([2., n/2])) <= 1e-6, 'motion region')
    sep = np.linalg.norm(x[:,:,:,None,:]-x[:,:,None,:,:],axis=-1) + np.eye(n)
    check(sep.min() >= .5 - 1e-6,'pairwise spacing')
    check(type(d['coords']) is int and n*4 <= d['coords'] <= 4*n*10000 and d['coords'] % n == 0, 'coordinate count')
    check(1 <= d['fixed_longest'] <= 1500 and d['fixed_steps'] > 0, 'fixed QT budget')
    for k,v in d.items():
        if k in ('sample_error','mean_error'):
            check(len(v)==5 and all(math.isfinite(t) and t >= 0 for t in v),'errors by method')
        else:
            check(math.isfinite(v),'finite summary')
    for k in ('stop_misses','saved_fails','gaps','violations','fixed_cap','fixed_longest','fixed_steps'):
        check(type(d[k]) is int and d[k]>=0,'counts')
    for k in ('gap_ratio','primal_ratio','power_error','leak_error','fixed_excess','fixed_decrease','fixed_complementarity'):
        check(d[k]>=0,'absolute magnitude')
    for count,ratio in [('gaps','gap_ratio'),('violations','primal_ratio')]:
        check((d[count]>0)==(d[ratio]>1),'reported coordinate failures')


def verify_source(f, original):
    check(list(original['methods']) == list(METHODS) and original['figure']==f, 'method order')
    series = {q['label']:q for q in original['readings']}
    check(len(series)==len(original['readings'])==(8 if f==11 else 5),'source labels')
    check(len(original['reference'])==COUNT[f]//100,'source rows')
    for s,row in enumerate(original['reference']):
        n,m,point,_=condition(f,s)
        for j,name in enumerate(METHODS):
            if f==11 and name=='FPA-OPT':
                check(row[j] is None,'no EPS FPA optimum')
                continue
            key=name+(f' N={n}' if f==11 else '')
            check(key in series,'source line')
            line=series[key]
            check(len(line['x'])==len(line['y'])==(n-1 if f==11 else 11),'source series length')
            i=m-1 if f==11 else s
            check(abs(line['x'][i]-point)<1e-4,'source coordinate')
            check(math.isfinite(line['y'][i]) and line['y'][i]==row[j],'source reading')


def summarize(f, rows, original):
    check(len(rows)==COUNT[f], 'complete original setting count')
    verify_source(f,original)
    earlier, fresh, repaired = 0, [], []
    avg, paired = [], []
    for expected, row in enumerate(rows):
        i, values, cross, restored, d, pos = decode(row)
        check(i == expected, 'missing or duplicate geometry')
        n,m,point,kappa = condition(f, i//100)
        if restored:
            repaired.append(i)
        if i < HISTORICAL[f]:
            earlier += 1
            check(d is None and pos is None, 'previously checked state')
        else:
            check(d is not None and pos is not None, 'expected new diagnostics')
            verify_new(d,pos,n)
            fresh.append(d)
        avg.append(values)
        paired.append(cross)
    table=[]
    avg=np.array(avg).reshape(-1,100,2,5)
    for slot,sample in enumerate(avg):
        n,m,point,kappa=condition(f,slot)
        refs=original['reference'][slot]
        check(len(refs)==5 and refs.count(None)==(1 if f==11 else 0), 'plotted methods')
        for j, method in enumerate(METHODS):
            y=refs[j]
            check((y is None)==(f==11 and method=='FPA-OPT'),'reference availability')
            for l, lane in enumerate(LANGUAGES):
                block = sample[:,l,j].tolist()
                value=math.fsum(block)/100
                table.append(dict(slot=slot, N=n, M=m, point=point, kappa=kappa, method=method,
                    language=lane, mean=value, se=statistics.stdev(block)/10, reference=y,
                    signed=value-y if y is not None else None))
    metrics={}
    for lane in LANGUAGES:
        plotted=[r for r in table if r['language']==lane and r['reference'] is not None]
        check(len(plotted)==(48 if f==11 else 55),'reference coverage')
        worst=max(plotted,key=lambda r:abs(r['signed']))
        metrics[lane]=dict(count=len(plotted), mean_absolute_error=statistics.fmean(abs(r['signed']) for r in plotted),
            maximum_absolute_error=abs(worst['signed']), worst=worst)
    counts={k:sum(a[k] for a in fresh) for k in ('stop_misses','saved_fails','gaps','violations','fixed_cap','coords','fixed_steps')}
    maxima={k:max(max(r[k]) if isinstance(r[k],list) else r[k] for r in fresh)
        for k in NEW if k not in counts and k not in ['min_slack','min_increase']}
    return dict(figure=f, historical=earlier, fresh=len(fresh), stored_rates=len(rows)*10000,
                freshly_checked_rates=len(fresh)*10000, recovered_python_ordinals=repaired, checks=counts,
                maximum=maxima, min_slack=min(r['min_slack'] for r in fresh),
                min_increase=min(r['min_increase'] for r in fresh),
                max_sample_difference_by_method=np.max(paired,axis=0).tolist(),
                max_mean_difference=float(np.max(abs(avg[:,:,0,:]-avg[:,:,1,:]))),
                graphic_errors=metrics, paper_pass=False),table


def verify(f):
    root=HERE/f'fig{f:02d}'
    get=lambda name:json.loads((root/name).read_text(encoding='utf8'))
    blocks=[get(f'block-{i:02d}.json') for i in range(COUNT[f]//50)]
    check(all(len(b)==50 for b in blocks),'block size')
    rows=sum(blocks, [])
    summary,table=summarize(f,rows,get('source.json'))
    def match(a,b):
        if isinstance(b,float):
            check(abs(a-b)<1e-10,'recorded floating point statistic')
        elif isinstance(b,dict):
            check(set(a)==set(b),'fields')
            for key in b:match(a[key],b[key])
        elif isinstance(b,list):
            for x,y in zip(a,b,strict=True):match(x,y)
        else:
            check(a==b,'summary value')
    match(summary,get('checks.json'))
    match(table,get('means.json'))
    return summary


if __name__=='__main__':
    for figure in COUNT:
        q=verify(figure)
        print(figure,q['historical'],'earlier,',q['fresh'],'new,',q['stored_rates'],'rates')
