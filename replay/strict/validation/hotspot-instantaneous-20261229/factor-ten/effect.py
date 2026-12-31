"""Figures 4a and 7 with both assignments of the 10 dB and 20 dB labels."""
from pathlib import Path
import sys
import math
import statistics
import json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
AP=ROOT.parent/'hotspot-fig9-20261229'/'aperture'
if __name__=='__main__':
    sys.path[:0]=list(map(str,(ROOT,AP,AP.parent)))
from chapter_summary import PER_HU,distribution,hu,contrast
from results import read,need,close,TARGETS,KEYS,SCHEMES,check,compress,expand,terminal,mean_se


TAILS=2*2*2*4*3*2
RADIUS=math.sqrt(math.log(TAILS/.05)/(2*1000))


def cluster_band(point,capped):
    """Two one-sided Hoeffding bounds on rates clustered by channel."""
    need(point['n']==point['total']==6000 and 0<=capped<=1000,'cluster size')
    below=point['known_below_interval']/6000
    through=point['known_through_interval']/6000
    need(0<=below<=through<=1 and 0<point['p']<1,'interval')
    lo=below-RADIUS
    hi=through+RADIUS
    def direction(extra):
        if lo-extra>point['p']:return 'below'
        if hi+extra<point['p']:return 'above'
        return 'undecided'
    return dict(left_floor=max(0.,lo),right_ceiling=min(1.,hi),
                population=direction(0.),allow_all_caps=direction(capped/1000))


def table(lane,records,twenty,points,limits,readings):
    need(lane in ('py','mt') and len(records)==len(twenty)==1000,'matched populations')
    grid=points['axes']['4a']['points'][-1]
    need(grid['U']==6 and grid['db']==10 and not grid['infeasible'],'user axis')
    need(limits['db']==10 and limits['count']==1000 and not limits['infeasible'],'bound bank')
    records=[expand(row,lane,reused_direct=False)for row in records]
    failures={k:[]for k in SCHEMES[:4]}
    scores={k:[]for k in SCHEMES}
    bounds={k:[]for k in SCHEMES}
    changes={k:[]for k in SCHEMES}
    users={k:[]for k in PER_HU}
    other={k:[]for k in PER_HU}
    checked={}
    for i,(r,s)in enumerate(zip(records,twenty,strict=True)):
        need(r['index']==s['index']==i and s['status']=='executed','observation order')
        for j,method in enumerate(SCHEMES):
            q,t=r['observations'][j],s['observations'][j]
            scores[method].append(q[1])
            changes[method].append(q[1]-t[1])
            if lane=='py':
                upper=limits['limits'][i][2 if j not in (2,3) else j-2]
                need(q[1]<=upper+1.e-8,'sum above bound')
                bounds[method].append(upper-q[1])
            if j<4 and not terminal(r['stops'][j]):failures[method].append(i)
            if method in users:
                for z,y in ((q,users),(t,other)):
                    draws=hu(z)
                    close(sum(draws),z[1],'six-user sum')
                    y[method].extend(draws)
        need(r['flags'][-1]==all(terminal(w)for w in r['stops']),'stopping flags')
    for name in KEYS:
        x=[r['verified'][name]for r in records]
        checked[name]=sum(x)if name in ('qt_calls','rank_above_one')else max(x)
    summary={}
    for k,x in scores.items():
        mu,s=mean_se(x)
        gain,se=mean_se(changes[k])
        a=dict(mean=mu,standard_error=s,change_from_twenty=gain,paired_se=se)
        if bounds[k]:a['minimum_slack']=min(bounds[k])
        if k in TARGETS:
            v=grid['methods'][k]
            a.update(reading=v['reading'],allowance=v['allowance'],signed=mu-v['reading'],
                     within=abs(mu-v['reading'])<=v['allowance'])
        summary[k]=a
    isolated={10:sum(not r['flags'][-1] for r in records),
              20:sum(not r['flags'][-1] for r in twenty)}
    cross={}
    for name,m in readings.items():
        cross[name]={}
        for db,b in ((10,users),(20,other)):
            tests={}
            avg=[]
            for j,key in enumerate(PER_HU):
                data=b[key]
                need(len(data)==6000,'CDF size')
                avg.append(statistics.fmean(data))
                tests[key]=distribution(data,dict(m,quantiles=m['quantiles'][j]),m['six_pixel_increment'])
            for entries in tests.values():
                for point in entries:point['bands']=cluster_band(point,isolated[db])
            counts={key:sum(pt['bands'][key]!='undecided'for q in tests.values()for pt in q)
                    for key in ('population','allow_all_caps')}
            cross[name][str(db)]=dict(excluded=counts,capped_channels=isolated[db],assignment='file' if m['file_db']==db else 'caption',cdf=tests,
                legend=contrast(avg,m['means'],.005),overlap=sum(t['decision']=='overlap'for u in tests.values()for t in u))
    failed=sorted(set(i for ids in failures.values()for i in ids))
    return dict(full=1000-len(failed),failed=failed,misses=failures,figure4a=summary,figure7=cross,checks=checked)


def summarize(source,root=ROOT):
    points=read(root/'axes/results.json')
    limits=read(root/'axes/limits-6-10.json')
    ref=read(root/'user-readings.json')
    result={}
    for lang,prefix in [('py','observed'),('mt','native')]:
        original=[r for i in range(0,1000,40)for r in read(root/f'{prefix}-{i:04d}.json')]
        rec=table(lang,source[lang],original,points,limits,ref)
        path='comparison.json'if lang=='py'else 'native-comparison.json'
        stored=read(root/path)['endpoints']['figure7']
        for key,p in stored.items():
            z=rec['figure7'][key]['20']
            need(z['overlap']==sum(t['decision']=='overlap'for ts in p['cdf'].values()for t in ts),'earlier CDF')
            for j,k in enumerate(PER_HU):
                close(z['legend']['estimates'][j],p['legend']['estimates'][j],'earlier average')
                for q,r in zip(z['cdf'][k],p['cdf'][k],strict=True):
                    close(q['known_quantile'],r['known_quantile'],'earlier quantile')
        result[lang]=rec
    return dict(db=10,samples=1000,evaluations_per_method=6000,full_paper_pass=False,
                confidence=dict(tails=TAILS,error=.05,radius=RADIUS,clusters=1000),**result)


def pages():
    return {l:[x for i in range(0,1000,50)for x in read(HERE/f'{l}-{i:04d}.json')]for l in ('py','mt')}


if __name__=='__main__':
    result=summarize(pages())
    for lang in ('py','mt'):
        print(lang,result[lang]['full'],result[lang]['figure4a'])

