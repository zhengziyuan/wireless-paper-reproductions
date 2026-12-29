"""Rebuild the second independent bank and compare distributions across streams."""
from bisect import bisect_right
from pathlib import Path
import json
import math
import statistics
from chapter_summary import (HERE, ORDER, SOURCE, FIVE, PER_HU, MEAN, iterations, timings, compare,
                             hu, load_rows, supplement)
from instant import need,read,close,summary,check
from records import review


def distance(x,y):
    """Two-sample empirical distance. Use the right limit at every tied value."""
    a,b=sorted(x),sorted(y)
    need(min(len(a),len(b))>=2,'samples')
    ks=max(abs(bisect_right(a,v)/len(a)-bisect_right(b,v)/len(b))for v in set(a+b))
    return dict(python=MEAN(a),matlab=MEAN(b),delta=MEAN(b)-MEAN(a),ecdf_gap=ks,
                independent_se=math.sqrt(statistics.variance(a)/len(a)+statistics.variance(b)/len(b)))


def streams(py,mt):
    def profile(rows):
        return [MEAN([s[i]for s in map(hu,rows)])for i in range(6)]
    out={}
    for k in ORDER:
        d=distance([v[1]for v in py[k]],[v[1]for v in mt[k]])
        d.update(user_means=dict(python=profile(py[k]),matlab=profile(mt[k])))
        out[k]=d
    return out


def validate(rows,case):
    n=len(rows)
    need(1<=n<=1000,'size')
    need(len({r['artifact']for r in rows})==len({r['rng']['after']for r in rows})==n,'unique results')
    for i,r in enumerate(rows):
        valid=review(r,i)
        need(valid or r['flags']==[True,False,True,True,False],'primary decision')
        if not valid:
            need(r['stops'][1][4]>1e-6 and r['stops'][1][5]==5000,'RGD cap')
        need(len(r['artifact'])==64 and len(r['rng']['before'])==len(r['rng']['after'])==64,'digests')
        if i:
            need(r['rng']['before']==rows[i-1]['rng']['after'],'state continuity')
        close(r['phase'][0],r['rng']['start'],'gradient start')
        v=r['verified']
        need(0<=v['signal_error']<1e-8 and 0<=v['derivative_error']<1e-10,'independent receiver and score')
        need(v['qt_calls']==sum(s[0]for s in r['stops']),'step count')
        need(0<=v['qt_gap']<=1.e-7 and 0<=v['sdp_gap']<=1.e-7 and -1e-8<=v['initial_gap']<1.e-7,'gaps')
        need(1<=v['maximum_rank_columns']<=26 and 0<=v['rank_above_one']<=r['stops'][0][0],'factor rank')
        need(0<=v['warm_retries']<=v['qt_calls'] and 0<=v['newton_steps']<=120*26*r['stops'][0][0],'Newton work')
        need(0<=v['halvings']<=49*r['stops'][1][5],'Armijo work')
    old=case['matlab']
    need(check(old,0)and rows[0]['flags'][-1],'first control')
    need([t[0]for t in old['stops']]==[t[0]for t in rows[0]['stops']],'matched stop counts')
    need(old['stops'][1][5]==rows[0]['stops'][1][5],'matched phase count')
    for u,v,g in zip(rows[0]['observations'],old['observations'],rows[0]['control'],strict=True):
        close(u[1]-v[1],g,'native control')
    return summary(rows,28000)


def reduce_banks(rows,extras,case,refs,users,pyrows):
    base=validate(rows,case)
    need(len(rows)==len(pyrows)==1000,'full samples')
    need(set(extras)=={str(i)for i in base['nonpasses']},'sensitivity set')
    lanes={k:[r['observations'][j]for r in rows]for j,k in enumerate(ORDER)}
    ys={k:[r['observations'][j]for r in pyrows]for j,k in enumerate(ORDER)}
    for i,r in enumerate(pyrows):
        review(r,i)
    ext=lanes['TwoStage'].copy()
    changes={}
    for s,v in extras.items():
        i=int(s)
        need(v['index']==i and len(v['artifact'])==64 and 0<=v['max_gap']<=1e-7,'extra')
        need(0<=v['signal_error']<1e-8 and 0<=v['derivative_error']<1e-10,'extra signal')
        ext[i]=supplement(v,rows[i])
        changes[s]=ext[i][1]-lanes['TwoStage'][i][1]
    verified=[r['verified']for r in rows]
    diag=dict(ceilings={k:max(v[k]for v in verified)for k in
              ('qt_gap','sdp_gap','initial_gap','signal_error','derivative_error','maximum_rank_columns')},
              totals={k:sum(v[k]for v in verified)for k in
              ('qt_calls','rank_above_one','newton_steps','warm_retries','halvings')},
              actual_steps={k:sum(r['stops'][j][0]for r in rows)for j,k in enumerate(ORDER[:4])},
              rgd_steps=sum(r['stops'][1][5]for r in rows),
              worst_protected_margin=min(min(s[8:])-10**.3 for r in rows for s in r['observations']),
              highest_power=max(s[0]for r in rows for s in r['observations']))
    return dict(population=len(rows),order=ORDER,plot_order=FIVE,user_order=PER_HU,primary=base,
                control=rows[0]['control'],diagnostics=diag,streams=streams(ys,lanes),
                figure2=iterations(rows,refs['readings']['2']),figure3=timings(rows,refs['readings']['3']),
                endpoints=compare(lanes,refs,users),extended=compare(dict(lanes,TwoStage=ext),refs,users),
                changes=changes)


def load_native(root=HERE):
    rows=[]
    for path in sorted(root.glob('native-[0-9][0-9][0-9][0-9].json')):
        data=read(path)
        need(path.name==f'native-{len(rows):04d}.json' and len(data)==40,'native pages')
        rows.extend(data)
    return rows


def reproduce(root=HERE):
    return reduce_banks(load_native(root),*(read(root/(k+'.json'))for k in
        ('native-sensitivity','native-case','reference','user-readings')),load_rows(root))


if __name__=='__main__':
    data=json.loads(json.dumps(reproduce(),allow_nan=False))
    need(data==read(HERE/'native-comparison.json'),'native comparison')
    print('Verified',len(data['streams']),'methods on',data['population'],'independent native samples.')
