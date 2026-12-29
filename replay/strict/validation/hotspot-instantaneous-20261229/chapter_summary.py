"""Statistics with explicit endpoints for the chapter's instantaneous-CSI experiment."""
from collections import Counter
import math
from pathlib import Path
import statistics
import sys
import json

HERE=Path(__file__).resolve().parent
NINE=HERE.parent/'hotspot-fig9-20261229'
if NINE.is_dir():
    sys.path.insert(0,str(NINE))
from instant import need, check, read, close, numerical, physical, terminal, summary, read_batch
from records import ORDER, SOURCE, review, stop
from source_marks import PER_HU, FIVE
from bounds import intervals

TIME_ORDER=('TwoStage_phase','TwoStage','AO_phase','AO')
MEAN=statistics.fmean


def hu(row):
    return [math.log1p(v)/math.log(2)for v in row[2:8]]


def distribution(data,mark,unit):
    return [intervals(data,len(data),p,q,unit)
            for p,q in zip(mark['probabilities'],mark['quantiles'],strict=True)]


def supplement(s,row):
    """Separate sensitivity experiment, changing only the RGD cap."""
    need(row['stops'][1][5]==5000 and row['stops'][1][4]>1.e-6,'expected prior RGD cap')
    need(5000<s['iterations']<=100000 and 0<=s['residual']<=1.e-6,'extension')
    need(s['prefix_error']==0 and s['minimum_increase']>=-1e-10,'prefix and monotonicity')
    need(physical(s['observation'])and all(numerical(s['checks'])),'extended checks')
    need(terminal(stop(s['qt']))and s['checks'][3]==len(s['qt'])-1,'extended beam stop')
    close(s['qt'][-1],s['observation'][1],'extended sum')
    need(len(s['phase_f64_sha256'])==64,'phase trace digest')
    return s['observation']


def contrast(values,readings,unit):
    need(len(values)==len(readings),'reference coordinates')
    errors=[a-b for a,b in zip(values,readings,strict=True)]
    return dict(estimates=values,readings=readings,signed=errors,interval=unit,
                within=sum(abs(x)<=unit for x in errors),maximum=max(map(abs,errors)))


def timings(rows,q):
    out={}
    for name in ('saved','new'):
        group=[r['cpu'] for r in rows if r['kind']==name and r['cpu'] and not r.get('resume')]
        if not group:
            continue
        idx=(3,2,5,4)
        d=contrast([MEAN(r[k]for r in group)for k in idx],[r[5]for r in q['values']],q['four_pixel_increment'])
        d.update(N=len(group),medians=[statistics.median(r[k]for r in group)for k in idx])
        out[name]=d
    return dict(order=TIME_ORDER,groups=out,excluded=len(rows)-sum(d['N']for d in out.values()))

def iterations(rows,marks):
    # The number still being updated is included beside each mean. Initialization
    # is index zero. Once stopped, the last observed rate is displayed unchanged.
    out={}
    for lane,name in enumerate(SOURCE[:3]):
        histories=[r['traces'][lane]for r in rows]
        mean=[];present=[]
        for j in range(121):
            mean.append(MEAN(h[min(j,len(h)-1)]for h in histories))
            present.append(sum(j<len(h)for h in histories))
        c=contrast([mean[i]for i in marks['x']],marks['values'][lane],marks['four_pixel_increment'])
        c.update(mean=mean,observed=present,last=max(map(len,histories))-1)
        out[name]=c
    return out


def compare(obs,refs,users):
    m=refs['readings']
    means=[];bars=[];hist={};individual={}
    for j,k in enumerate(FIVE):
        sample=obs[k]
        sums=[s[1]for s in sample]
        means.append(MEAN(sums))
        by_user=[MEAN(col)for col in zip(*map(hu,sample),strict=True)]
        close(sum(by_user),means[-1],'HU averages')
        bars.append(contrast(by_user,m['6']['values'][j],4*5.5/463))
        h=m['5']
        hist[k]=distribution(sums,dict(h,quantiles=h['quantiles'][j]),h['four_pixel_increment'])
    for key,u in users.items():
        avg=[];cdf={};mass=[]
        for j,k in enumerate(PER_HU):
            rates=[x for s in obs[k]for x in hu(s)]
            avg.append(MEAN(rates))
            cdf[k]=distribution(rates,dict(u,quantiles=u['quantiles'][j]),u['six_pixel_increment'])
            mass.append(sum(x<=math.log2(3) for x in rates)/len(rates))
        individual[key]=dict(by_file=u['file_db'],by_caption=u['caption_db'],cdf=cdf,
            legend=contrast(avg,u['means'],.005),at_log2_3=mass)
    return dict(figure4b=contrast(means,[y[-1]for y in m['4b']['values']],m['4b']['four_pixel_increment']),
                figure5=hist,figure6=dict(bars=bars,legend=contrast([x/6 for x in means],m['6']['legend'],.005)),
                figure7=individual)


def figure9(rows,refs):
    m=refs['readings']['9']
    from instant import HERE as FIRST
    resolved=read(FIRST/'completed.json')
    need(m['x'][0]==resolved['elements']==4000 and len(rows)==resolved['completed']==1000,'Figure 9 aperture')
    missing=[r['index']for r in rows if not r['flags'][-1]]
    need(missing==resolved['earlier_failures']==[356,398,403,824]and tuple(resolved['orders'])==ORDER,'Figure 9 gaps')
    replaced=dict(zip(missing,resolved['replacements'],strict=True))
    values=[replaced[j]if j in replaced else [s[1]for s in r['observations']] for j,r in enumerate(rows)]
    means=[MEAN(r[ORDER.index(k)]for r in values)for k in FIVE]
    for k,v in zip(FIVE,means,strict=True):
        close(v,resolved['means'][ORDER.index(k)],'Figure 9 completed mean')
    return contrast(means,[y[0] for y in m['values']],m['four_pixel_increment'])


def native_coverage(rows,supplements,panels,case):
    need(check(case['matlab'],0)and case['python_first_matches'],'one independent native realization')
    for series,idx in zip(case['native_traces'],(2,3,0),strict=True):
        z=case['matlab']
        close(series[-1],z['observations'][idx][1],'native trace')
        stopval=stop(series)
        for x,y in zip(stopval,z['stops'][idx],strict=True):
            close(x,y,'native trace stopping')
    result=Counter()
    pos=0;errors=[0.]*3;gerr=serr=0.
    for p in panels:
        need(pos==p['first']<=p['last']<len(rows),'contiguous native range')
        data=rows[pos:p['last']+1]
        pos+=len(data)
        extra=sum(len(supplements.get(str(r['index']),{}))for r in data)
        repaired=[r['index']for r in data if r['kind']=='repaired']
        fresh=sum(r['kind']=='new'for r in data)
        states=sum(rows[i]['verified']['terminal_states']for i in repaired)+fresh*6+extra
        expected=dict(rows=len(data)*6+extra,states=states,gradients=len(repaired)+fresh+extra)
        for k,v in expected.items():
            need(v==p[k],'native coverage '+k)
            result[k]+=v
        need([r[0]for r in p['lift']]==repaired,'native lift indices')
        for i,gap,score,err,projection in p['lift']:
            need(-1.e-11<=gap<=1.e-7 and abs(gap-rows[i]['verified']['first_gap'])<1.e-10,
                 'MATLAB dual bound')
            need(math.isfinite(score)and 0<=err<1.e-8 and 0<=projection<1.e-7,'native candidate')
        result['lifts']+=len(repaired)
        for j,e in enumerate(p['signal_errors']):
            need(0<=e<1.e-8,'maximum signal gap')
            errors[j]=max(errors[j],e)
        need(0<=p['sum_error']<2.e-10 and 0<=p['maximum_gradient_error']<1.e-9,'rate and derivative')
        gerr=max(gerr,p['maximum_gradient_error'])
        serr=max(serr,p['sum_error'])
    need(pos==len(rows),'missing MATLAB check')
    return dict(result,signal_errors=errors,sum_error=serr,gradient_error=gerr,
                native_samples=1,native_rates=[s[1]for s in case['matlab']['observations']])


def verify_rows(rows):
    ids=set();digests=set()
    for i,r in enumerate(rows):
        ok=review(r,i)
        need(len(r['artifact'])==len(r['rng']['after'])==64,'artifact identity')
        ids.add(r['artifact'])
        digests.add(r['rng']['after'])
        need(ok or r['flags']==[True,False,True,True,False],'non-RGD failure')
        close(r['rng']['start'],r['phase'][0],'phase at initialization')
        if r['kind']=='saved':
            need(i<353 and r['cpu'] is not None,'prior sample')
            continue
        v=r['verified']
        need(0<=v['signal_error']<1.e-8 and 0<=v['derivative_error']<1.e-10,'terminal evaluation')
        if r['kind']=='repaired':
            old=r['original_failure']
            need(i<353 and not check(old,i)and old['status']=='failed','retained failure')
            need(old['block']=='AO_phase_subproblem'and len(r['continuation_sha256'])==64,'failed block')
            need(v['maximum_gap']<=1.e-7 and v['first_gap']<=1.e-7 and v['steps']>=1,'repair bound')
            need(v['terminal_states']in (5,6)and r['cpu'] is None,'retained states')
        else:
            need(i>=353 and r['kind']=='new' and r['cpu'] is not None,'new sample')
            need(v['qt_calls']==sum(s[0]for s in r['stops']),'active steps')
            need(0<=v['qt_gap']<=1.e-7 and 0<=v['sdp_gap']<=1.e-7,'full gaps')
            need(1<=v['maximum_rank_columns']<=26 and 0<=v['rank_above_one']<=r['stops'][0][0],'factors')
    need(len(ids)==len(digests)==len(rows),'duplicate realization')


def evaluate(rows,supplements,panels,case,refs,users,aperture):
    count=len(rows)
    need(1<=count<=1000,'population')
    verify_rows(rows)
    base=summary(rows,28000)
    need(set(supplements)=={str(i)for i in base['nonpasses']},'unmatched supplement')
    need(all({k:v[k]for k in ('file_db','caption_db','means')}==refs['readings'][code]
             for code,v in users.items())and set(users)=={'7a','7b'},'panel labels')
    lanes={k:[r['observations'][j]for r in rows]for j,k in enumerate(ORDER)}
    extended=lanes['TwoStage'].copy()
    changes={}
    for idx,d in supplements.items():
        need(set(d)==({'python','matlab'}if idx=='41'else {'python'}),'sensitivity paths')
        for lang,extra in d.items():
            current=supplement(extra,rows[int(idx)])
            if lang=='python':
                extended[int(idx)]=current
        changes[idx]=extended[int(idx)][1]-lanes['TwoStage'][int(idx)][1]
    new=[r['verified']for r in rows if r['kind']=='new']
    fixes=[r for r in rows if r['kind']=='repaired']
    old=summary([r.get('original_failure',r) for r in rows[:353]],28000)
    diag=dict(rows=dict(Counter(r['kind']for r in rows)),
              regrouped_frozen=sum(v['terminal_states']for v in (r['verified']for r in fixes)),
              original=old,restored_indices=[r['index']for r in fixes],
              max_recovered_gap=max((r['verified']['maximum_gap']for r in fixes),default=None),
              ceilings={k:max((v[k]for v in new),default=None)for k in ('qt_gap','sdp_gap','signal_error','derivative_error','maximum_rank_columns')},
              totals={k:sum(v[k]for v in new)for k in ('qt_calls','rank_above_one','secondary_search','halvings')},
              actual_steps={k:sum(r['stops'][j][0]for r in rows)for j,k in enumerate(ORDER[:4])},
              rgd_steps=sum(r['stops'][1][5]for r in rows),
              worst_protected_margin=min(min(s[8:])-10**.3 for r in rows for s in r['observations']),
              highest_power=max(s[0]for r in rows for s in r['observations']))
    return dict(population=count,order=ORDER,plot_order=FIVE,user_order=PER_HU,
                diagnostics=diag,primary=base,matlab=native_coverage(rows,supplements,panels,case),
                figure2=iterations(rows,refs['readings']['2']),figure3=timings(rows,refs['readings']['3']),
                endpoints=compare(lanes,refs,users),extended=compare(dict(lanes,TwoStage=extended),refs,users),
                changes=changes,figure9=figure9(aperture,refs))


def load_rows(root=HERE):
    pages=sorted(root.glob('observed-????.json'))
    rows=[]
    for path in pages:
        part=read(path)
        need(path.name==f'observed-{len(rows):04d}.json' and 1<=len(part)<=40,'page coverage')
        rows+=part
    return rows


def recompute(root=HERE):
    rows=load_rows(root)
    return evaluate(rows,*(read(root/(f+'.json'))for f in
                 ('extensions','native-panels','native-case','reference','user-readings')),read_batch(4000))


if __name__=='__main__':
    got=json.loads(json.dumps(recompute(),allow_nan=False))
    need(got==read(HERE/'comparison.json'),'comparison')
    print('Verified',got['population'],'rows,',got['matlab']['states'],'receiver states,',
          len(got['primary']['nonpasses']),'primary samples outside the stopping test.')

