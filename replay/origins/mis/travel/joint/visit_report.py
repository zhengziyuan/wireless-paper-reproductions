"""One observation per original plot entry, all in linear SNR.

Reconstruct fields and local witnesses without running the search. Repeated
hardware configurations keep their original chart-specific comparison.
"""
from collections import Counter
import io
import csv
import math
from review_more import audit,inputs,load_all,read,HOME,need,np,geometry

EPS=1.e-6
STAGES=(1,2,4)


def load(folder=HOME,early=False):
    raw,items=load_all(folder/'states')
    revised=read(folder/'expanded.json')
    result=audit(raw,items,revised)
    need(sum(d['passed']for v in result.values()for d in v['current'])==2115,
          'three budgets for 705 geometries')
    if early:
        a=audit(raw,items,read(folder/'projection.json'))
        need(sum(d['passed']for v in a.values()for d in v['previous'])==2100,'first audit')
        need(sum(d['passed']for v in a.values()for d in v['current'])==2114,'projection alone')
        for k in a:
            for z,w in zip(a[k]['current'],result[k]['current']):
                for field in ('score','moves','budget','gradient','gap'):
                    need(z[field]==w[field],'audit-only extension')
    return raw,items,result


def release(item,t):
    em,idx,D=geometry(item)
    k,m=em.shape
    phase=np.exp(1j*np.array(t['x']))
    sheets=np.tile(phase[:m],(len(D),1))
    sheets[np.arange(len(D))[:,None],idx]*=phase[m:]
    F=.01*abs(em@sheets.T)**2
    return float(F.max(axis=1).min())


def measurements(old,item,row):
    scale=row['action']['scale']
    s=dict(figure=item['figure'],point=item['point'],code=item['code'],users=item['K'],
           first_cells=math.prod(item['m']),second_cells=math.prod(item['n']),
           first_only=item['first'],comparator=item['compare'],comparator_upper=item['ceiling'],
           trip=item['trip'],original_free=item['free'])
    for j,mult in enumerate(STAGES):
        d=row['current'][j]
        start=old['levels'][j]
        t=row['action']['levels'][j]
        free=release(item,t)
        need(d['score']>=max(start['incumbent']*scale,start['screen']*scale,
            start['initial']*scale,item['values'][j+1],s['first_only'])-EPS,'protected incumbent')
        need(free>=d['score']-1.e-8 and d['moves']<=d['budget'],'population')
        suffix=str(mult)
        s['locked_'+suffix]=item['values'][j+1]
        s['before_'+suffix]=row['previous'][j]['score']
        s['joint_'+suffix]=d['score']
        s['moves_'+suffix]=d['moves']
        s['unlocked_'+suffix]=free
    s['free_pool']=max(s['original_free'],*[s['unlocked_'+str(j)]for j in STAGES])
    return s


def records(folder=HOME,early=False):
    rows,items,states=load(folder,early)
    d={a['code']:a for a in rows}
    points=[measurements(d[r['code']],r,states[r['code']])for r in inputs()]
    need(Counter(z['figure']for z in points)=={9:591,10:72,11:48},'all entries')
    need(len({(z['figure'],z['point'])for z in points})==711,'plot keys')
    return points


def summarize(points):
    data=[]
    for f in (9,10,11):
        rows=[x for x in points if x['figure']==f]
        for stage in STAGES:
            j=str(stage)
            def count(test):
                return sum(bool(test(z))for z in rows)
            data.append(dict(figure=f,times=stage,entries=len(rows),
                locked_below_first=count(lambda z:z['locked_'+j]<z['first_only']-EPS),
                joint_below_first=count(lambda z:z['joint_'+j]<z['first_only']-EPS),
                better_than_locked=count(lambda z:z['joint_'+j]>z['locked_'+j]+EPS),
                improved_on_free=count(lambda z:z['joint_'+j]>z['original_free']+EPS),
                locked_wins=count(lambda z:z['locked_'+j]>z['comparator']+EPS),
                joint_wins=count(lambda z:z['joint_'+j]>z['comparator']+EPS),
                locked_above_bound=count(lambda z:z['locked_'+j]>z['comparator_upper']+EPS),
                joint_above_bound=count(lambda z:z['joint_'+j]>z['comparator_upper']+EPS),
                reaches_95_percent=count(lambda z:z['joint_'+j]>=.95*z['free_pool']-EPS),
                reaches_100_percent=count(lambda z:z['joint_'+j]>=z['free_pool']-EPS)))
    return data


def table(items):
    stream=io.StringIO()
    w=csv.DictWriter(stream,fieldnames=items[0].keys(),lineterminator='\n')
    w.writeheader()
    w.writerows(items)
    return stream.getvalue()


def equilibrium(folder=HOME):
    rows,items,states=load(folder)
    out=[]
    for j,row in enumerate(rows):
        z=states[row['code']]
        for index,level in enumerate(row['levels']):
            d=z['current'][index]
            t=z['action']['levels'][index]
            proof=t.get('proof',{})
            info=t.get('additional',{})
            cost=level['cost']
            out.append(dict(index=j,code=row['code'],copies=level['times'],
                    starts=cost['starts'],screened=cost['screen_states'],
                    initial_fits=cost['fits'],approach=level['source'],first_test=level['status'],
                    trials=info.get('trials',0),expanded=info.get('expand',0),
                    final_method=proof.get('proof','common'),groups=len(proof.get('checks',[])),
                    upper_local=d['change'],gradient=d['gradient'],slack=d['gap'],
                    normalized_initial=level['value'],normalized=d['normalized'],score=t['value']*row['scale'],
                    passed=int(d['passed'])))
    return out
