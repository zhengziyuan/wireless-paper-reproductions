"""Regenerate panel data from paired instantaneous-channel results."""
from pathlib import Path
import math
import csv
import io
import numpy as np
from check_bank import rows,read,settings,need,HERE,FOLDER,METHODS
from instant_study import stats

SOURCE=HERE.parents[1]/'strict/validation/hotspot-instantaneous-20261229'
PLOT=('Direct','Random','AO20','TwoStage','Alternating')
EXTRA=('Trust','Polished','Joint')
USER=('Direct','Random','Alternating','TwoStage')
TIMES=('phase','TwoStage','AO_phase','Alternating')
CONVERGENCE=('Direct','Random','Alternating')
CONTRAST=(('Random','Direct'),('TwoStage','Random'),('Trust','TwoStage'),
        ('AO20','Random'),('Alternating','AO20'),('Polished','Alternating'),
        ('Joint','Alternating'),('Joint','TwoStage'),('Joint','Trust'),
        ('Polished','Trust'),('Polished','Joint'),('Joint','Joint100'))


def series(q,x):
    return {k:np.array(v)for k,v in {**q['raw'],**x['raw']}.items()}


def controls(panel,index,q,x):
    if panel in ('4a','4b'):
        return index,'hotspot users'
    if panel=='9':return index,'archive position'
    if panel=='7':return index,'satellite Rician dB'
    return 3*index,'nominal satellite Rician dB'


def summary_row(q,x,scheme,y,source,j):
    methods={**q['methods'],**x['methods']}
    val=stats(y)
    p=q['panel']
    a,unit=controls(p,q['index'],q,x)
    r=methods.get(scheme)
    ref=None;diff=None;tol=None;within=None
    if p!='7' and scheme in PLOT:
        pic=source[p]
        ix=q['index']-1 if p in ('4a','4b','9')else q['index']
        if p!='9':need(a==pic['x'][ix],'abscissa')
        ref=pic['values'][PLOT.index(scheme)][ix]
        tol=pic['four_pixel_increment']
        diff=val['mean']-ref
        within=abs(diff)<=tol
    if r:
        steps=r['mean_steps'];calls=r['mean_calls']
        ok=r['stopped'];capped=len(r['budget']);blocked=len(r['blocked'])
    else:steps=calls=ok=capped=blocked=None
    return dict(setting=j,panel=p,index=q['index'],abscissa=a,unit=unit,users=q['users'],cells=q['M'],
            rician=q['beta'],db=10*math.log10(q['beta']),amplitude=q['gain'],scheme=scheme,n=len(y),
            average=val['mean'],SE=val['se'],P10=val['quantiles'][0],median=val['quantiles'][1],P90=val['quantiles'][2],
            mean_steps=steps,mean_calls=calls,passes=ok,limit=capped,blocked=blocked,
            paper=ref,difference=diff,reading_tolerance=tol,inside=within)


def paired(q,x,j):
    y=series(q,x)
    report=[]
    for a,b in CONTRAST:
        d=y[a]-y[b]
        v=stats(d)
        report.append(dict(setting=j,panel=q['panel'],index=q['index'],first=a,second=b,n=len(d),
           difference=v['mean'],SE=v['se'],low=v['mean']-1.96*v['se'],high=v['mean']+1.96*v['se'],
           P10=v['quantiles'][0],median=v['quantiles'][1],P90=v['quantiles'][2],
           better=int(sum(d>1.e-7)),worse=int(sum(d< -1.e-7)),ties=int(sum(abs(d)<=1.e-7))))
    return report


def single_trial(users,source,profiles,index):
    p=source['6']
    baseline=[]
    for tag in (*PLOT,*EXTRA):
        x=np.array(users[tag])
        q=stats(x.mean(axis=1))
        value=x.mean(axis=0)
        for i in range(6):
            paper=p['values'][PLOT.index(tag)][i]if tag in PLOT else None
            legend=p['legend'][PLOT.index(tag)]if tag in PLOT else None
            baseline.append(dict(scheme=tag,user=i+1,mean=float(value[i]),SE=stats(x[:,i])['se'],
                silent=float((x[:,i]<1.e-7).mean()),average=q['mean'],average_SE=q['se'],
                reading=paper,legend=legend,difference=float(value[i]-paper)if paper is not None else None))
    return baseline


def user_grid(users,panels,db):
    rows=[]
    for t,label in panels.items():
        need(t in ('7a','7b'),'panel')
        mapping='file' if db==label['file_db']else 'caption'
        need(db==label[mapping+'_db'],'label')
        for tag in (*USER,'AO20',*EXTRA):
            v=np.array(users[tag])
            estimate=stats(v.mean(axis=1))
            quant=np.quantile(v.ravel(),label['probabilities'],method='inverted_cdf')
            published=label['means'][USER.index(tag)]if tag in USER else None
            for i,prob in enumerate(label['probabilities']):
                mark=label['quantiles'][USER.index(tag)][i]if tag in USER else None
                gap=None if mark is None else float(quant[i]-mark)
                rows.append(dict(panel=t,mapping=mapping,db=db,scheme=tag,channels=len(v),
                    average_per_user=estimate['mean'],cluster_SE=estimate['se'],legend=published,probability=prob,
                    empirical=float(quant[i]),reading=mark,difference=gap,
                    inside=abs(gap)<=label['six_pixel_increment']if gap is not None else None))
    return rows


def timing(q,x,r):
    # Keep the additional instrumented AO run separate from the first batch.
    a=q['elapsed'].copy()
    if 'replay_ao'in x:
        a['AO_phase']=x['replay_ao']['phase_time']
        a['Alternating']=x['replay_ao']['elapsed']
    a.update(Trust=x['elapsed']['Trust'],Trust_phase=x['elapsed']['phase'],Joint=q['elapsed']['Joint'])
    a['Polished_extra']=x['elapsed']['Polished']
    z=[]
    for m in [*TIMES,'Direct','Random','Trust_phase','Trust','Joint','Polished_extra']:
        low=r['values'][TIMES.index(m)][q['index']-1] if m in TIMES else None
        z.append(dict(users=q['index'],scheme=m,batch_seconds=a[m],
                     elapsed_ms_per_channel=a[m]*1000/q['admission']['admitted'],historical_seconds=low))
    return z


def figures(source=SOURCE,folder=FOLDER):
    ref=read(source/'reference.json')['readings']
    marks=read(source/'user-readings.json')
    axis=[];pairs=[];times=[];iterations=[];cdf=[];bars=[];users=[]
    entered=0;excluded=[];residuals=[];counts=[]
    for j,(panel,index)in enumerate(settings()):
        q,x,u=rows(panel,index,folder)
        sv=series(q,x)
        N=len(sv['Joint'])
        entered+=N
        excluded.extend([dict(panel=panel,index=index,draw=v)for v in q['admission']['excluded']])
        axis.extend([summary_row(q,x,k,sv[k],ref,j)for k in (*PLOT,*EXTRA,'Joint20','Joint100')])
        pairs.extend(paired(q,x,j))
        for k,r in {**q['methods'],**x['methods']}.items():
            residuals.append(dict(panel=panel,index=index,scheme=k,n=N,stopped=r['stopped'],
                  line_exits=len(r['blocked']),capped=len(r['budget']),gap=r['gap'],
                  angle=r['angle'],minimum_protected_margin=r['worst_margin'],max_power_error=r['max_power_error'],
                  fixed_beam_norm=r.get('fixed_W_max'),fixed_beam_small=r.get('fixed_W_small')))
        counts.append(dict(setting=j,n=N,scaled_phase=q['phase']['stops'],trust_phase=x['phase']['stopped'],
             scaled_peak=q['phase']['absolute'],trust_peak=x['phase']['residual'],curvature=x['phase']['curvature'],
             scaled_stage=q['phase']['active_stopped'],trust_stage=x['phase']['active_stopped'],
             closest=x['matched']))
        if panel=='7':users.extend(user_grid(u,marks,index))
        if panel!='4b':continue
        times.extend(timing(q,x,ref['3']))
        if index!=6:continue
        bars=single_trial(u,ref,marks,index)
        frame=ref['2']
        for k,r in {**q['methods'],**x['methods']}.items():
            for pos,y in enumerate(r['means']):
                compare=pos in frame['x'] and k in CONVERGENCE
                value=frame['values'][CONVERGENCE.index(k)][frame['x'].index(pos)]if compare else None
                iterations.append(dict(scheme=k,step=pos,mean=y,reading=value,
                            difference=y-value if compare else None))
        source5=ref['5']
        for k in (*PLOT,*EXTRA):
            y=np.quantile(sv[k],source5['probabilities'],method='inverted_cdf')
            for l,pr in enumerate(source5['probabilities']):
                mark=source5['quantiles'][PLOT.index(k)][l]if k in PLOT else None
                d=float(y[l]-mark) if mark is not None else None
                cdf.append(dict(scheme=k,probability=pr,empirical=float(y[l]),reading=mark,
                       difference=d,inside=abs(d)<=source5['four_pixel_increment']if d is not None else None))
    need(len(axis)==380 and len(pairs)==len(CONTRAST)*38 and len(cdf)==24 and len(bars)==48,'table sizes')
    need(len(users)==96 and len(times)==60 and len(excluded)+entered==38000,'populations')
    tab=dict(panels=axis,changes=pairs,iterations=iterations,timing=times,quantiles=cdf,bars=bars,
             per_user=users,residuals=residuals,phases=counts)
    return tab,dict(accepted=entered,excluded=excluded)


def totals(t,a):
    def contrast(key):
        part=[r for r in t['changes']if (r['first'],r['second'])==key]
        need(len(part)==38,'pairs')
        y=[r['difference']for r in part]
        return dict(positive=sum(v>1.e-7 for v in y),negative=sum(v< -1.e-7 for v in y),
             low_above_zero=sum(r['low']>0. for r in part),min=min(y),max=max(y),
             trials_better=sum(r['better']for r in part),trials_worse=sum(r['worse']for r in part))
    def stops(key):
        r=[q for q in t['residuals']if q['scheme']==key]
        return dict(stopped=sum(z['stopped']for z in r),net=sum(z['n']for z in r),
            capped=sum(z['capped']for z in r),blocked=sum(z['line_exits']for z in r),
            norm=max(z['angle']for z in r),gap=max(z['gap']for z in r),
            max_power=max(z['max_power_error']for z in r),worst=min(z['minimum_protected_margin']for z in r))
    return dict(**a,comparisons={f'{a}-{b}':contrast((a,b))for a,b in CONTRAST},
            methods={k:stops(k)for k in METHODS},
            stages={k:sum(z[k]for z in t['phases'])for k in ('scaled_phase','trust_phase','scaled_stage','trust_stage')})


def export(table):
    f=io.StringIO()
    w=csv.DictWriter(f,list(table[0]),lineterminator='\n')
    w.writeheader();w.writerows(table)
    return f.getvalue()


def produce(source=SOURCE,folder=FOLDER):
    t,x=figures(source,folder)
    return dict(summary=totals(t,x),tables={k:export(z)for k,z in t.items()})


if __name__=='__main__':
    q=produce()
    need(q['summary']==read(HERE/'channel-summary.json'),'counts')
    for k,v in q['tables'].items():
        need(v==(HERE/('channel-'+k+'.csv')).read_text('utf-8'),'table '+k)
    print(q['summary'])
