"""Build the communication panel data, keeping axes and limits explicit."""
import csv
import io
import itertools
import json
import math
from collections import Counter
import numpy as np
from aperture import read,need,HERE,COMM,steering,shifts,rays,squared,unpack
from communication import Downlink,SNR
from comm_grid import controls,parse,key,load,ordering,TOTAL,STEPS,TOP,CAP


def verify(code,q):
    m,n,k=parse(code)
    need((q['first'],q['second'],q['users'])==(m,n,k),'case')
    model=Downlink(m,n,k)
    p=unpack(q['phi']);t=unpack(q['theta'])
    powers=SNR*squared(model.response(p,t))
    v=powers.max(axis=1)
    def error(a,b):return float(np.max(abs(np.asarray(a)-b)))
    need(error(v,q['per_user'])<1.e-9 and abs(min(v)-q['score'])<1.e-9,'received power')
    cert=q['certificate'];idx=np.array(cert['schedule'])
    need(error(powers[model.target,idx],v)<1.e-9,'maximizing placements')
    f,J=model.gradient(np.angle(np.r_[p,t]),idx)
    w=np.array(cert['multipliers'])
    need(w.min()>=0 and abs(w.sum()-1.)<1.e-10,'simplex')
    residual=float(np.linalg.norm(w@J))
    slack=float(w@(f-min(f)))
    need(abs(residual-cert['gradient'])<1.e-9 and abs(slack-cert['slack'])<1.e-9,'KKT audit')
    need(cert['passed']==(cert['gradient']<=1.e-5 and cert['slack']<=1.e-6),'pass field')
    rows=q['refinement']
    need(len(rows)==TOP+int(model.n>0) and len(set(a['start']for a in rows))==len(rows),'shortlist')
    # Ranking is in normalized objective units. A positive rescaling
    # preserves order, but three distinct returns can share the same
    # binary64 score in display units. Check the retained ID and its full
    # certificate rather than choosing a fresh ID to break a printed tie.
    chosen,=[r for r in rows if r['start']==q['selected']]
    need(chosen['score']==max(r['score'] for r in rows) and
         abs(chosen['score']-q['score'])<1.e-8 and
         chosen['score']==cert['last']*(SNR/model.scale),'maximal score')
    for a,b in [('passes','passed'),('gradient','gradient'),('slack','slack'),
                ('stop','return_reason'),('iterations','steps'),('first','first')]:
        need(chosen[a]==cert[b],'selected trace '+a)
    s=q['screening']
    for v in rows:
        need(v['iterations']<=CAP and v['passes']==(v['gradient']<=1.e-5 and v['slack']<=1.e-6)
             and v['start']in range(-int(model.n>0),s['count']),'trial')
        need(len(v['smooth'])==5 and all(t['steps']<=45 for t in v['smooth']),'continuation')
    need(len(s['means'])==STEPS+1 and q['score']+1.e-8>=s['best'],'screening')
    need(abs(s['prefix'][str(s['count'])]['peak']-s['best'])<1.e-8,'last budget')
    v=[s['prefix'][str(b)]['peak']for b in sorted(map(int,s['prefix']))]
    need(all(a<=b for a,b in zip(v,v[1:])),'nested budgets')
    return powers.size


def summarize(groups):
    ordered=ordering(read(COMM/'configurations.json'))
    combined={}
    totals={}
    for group,keys in ordered.items():
        w=groups[group]
        need(set(w)==set(keys),'complete '+group)
        powers=sum(verify(code,q)for code,q in w.items())
        n=200 if group=='extra'else TOTAL
        need(all(q['screening']['count']==n for q in w.values()),'count')
        need(not combined.keys()&w.keys(),'deduplication')
        attempts=[r for q in w.values()for r in q['refinement']]
        smooth=[r for t in attempts for r in t['smooth']]
        totals[group]=dict(items=len(w),starts=len(w)*n,checked_powers=powers,refined=len(attempts),
            trial_passes=sum(r['passes']for r in attempts),trial_reasons=dict(Counter(r['stop']for r in attempts)),
            continuation=dict(Counter(str(r['status'])for r in smooth)),
            selected_passes=sum(q['certificate']['passed']for q in w.values()),
            worst_norm=max(q['certificate']['gradient']for q in w.values()),
            max_slack=max(q['certificate']['slack']for q in w.values()),
            selected_control=sum(q['selected']==-1 for q in w.values()))
        combined.update(w)
    return combined,totals


def pattern(z,angles,printed):
    # All stored states are canonical, with column -> cos(azimuth).
    # Transpose the physical arrays back, then use the printed axes.
    m=z['first'];n=z['second']
    p=unpack(z['phi']).reshape(m);t=unpack(z['theta']).reshape(n)
    if printed:p=p.T;t=t.T
    uv=rays(np.array(angles),45.)
    A=steering(p.shape,uv,.5,not printed)
    table=shifts(p.shape,t.shape)
    w=np.tile(p.ravel(),(len(table),1))
    if t.size:
        w[np.arange(len(table))[:,None],table]*=t.ravel()
    return SNR*squared(A@w.T)


def beam_panel(record,z,reference,printed):
    dynamic,fixed,_=controls(record,printed)
    x=reference['x']
    d=pattern(z[dynamic],x,printed)
    b=pattern(z[fixed],x,printed)
    ref=np.asarray(reference['y']).T
    n=d.shape[1]
    need(ref.shape==(len(x),n+1),'panel geometry')
    raw=np.column_stack((d,b))
    # Keep the physical offset order. A second residual asks what a mere
    # permutation of the MIS legend could account for.
    loss=lambda perm:float(np.max(abs(ref-np.column_stack((d[:,perm],b)))))
    best=min(loss(perm)for perm in itertools.permutations(range(n)))
    common=abs(ref[:,-1]-b[:,0])
    return dict(x=x,values=raw.T.tolist(),direct_code=fixed,mis_code=dynamic,
                worst=float(np.max(abs(raw-ref))),after_permutation=best,
                fixed_gap=float(common.max()),mis_gap=float(np.max(abs(raw[:,:-1]-ref[:,:-1]))),
                mae=float(np.mean(abs(raw-ref))),allowance=reference['allowance'])


def entry(row,states,ref,printed=False):
    a,b,c=controls(row,printed)
    y=states[a];v=y['score'];s=states[b]['score'];control=states[c]['score']
    need(v>=s-1.e-8,'constant phase candidate')
    keyval=v/s if row['figure']==9 else v
    return dict(figure=row['figure'],point=row['point'],case=a,stationary=b,total_control=c,
                first_rows=row['first'][0],first_cols=row['first'][1],second_rows=row['second'][0],
                second_cols=row['second'][1],users=row['K'],split=row['scheme'],score=v,sms=s,
                sms_total=control,ratio=v/s,reported=keyval,readout=ref['value'],
                discrepancy=keyval-ref['value'],allowance=ref['allowance'],
                within=abs(keyval-ref['value'])<=ref['allowance'],
                passed=y['certificate']['passed'],baseline_pass=states[b]['certificate']['passed'])


def table(rows):
    b=io.StringIO()
    w=csv.DictWriter(b,list(rows[0].keys()),lineterminator='\n')
    w.writeheader();w.writerows(rows)
    return b.getvalue()

def describe(rows):
    out={}
    for f in (9,10,11):
        d=[r for r in rows if r['figure']==f]
        e=np.array([r['discrepancy']for r in d])
        ref=np.array([r['readout']for r in d])
        out[str(f)]=dict(n=len(e),mean=float(e.mean()),mean_abs=float(abs(e).mean()),
                       median_abs=float(np.median(abs(e))),worst=float(abs(e).max()),
                       median_relative=float(np.median(abs(e)/ref)),within=sum(r['within']for r in d),
                       better=sum(r['discrepancy']>r['allowance']for r in d),
                       same_aperture_gain=sum(r['score']>r['sms']+1.e-6 for r in d))
    need([v['n']for v in out.values()]==[600,108,48],'all plots')
    return out


def best_by_size(rows):
    heat=[]
    for m in (6,8,10):
        for k in (8,16,32):
            d=[t for t in rows if t['figure']==9 and t['first_rows']==m and t['users']==k]
            need(len(d)==m*m,'all second layers')
            peak=max(d,key=lambda t:t['score'])
            full=next(r for r in d if r['second_rows']==m==r['second_cols'])
            need(full['ratio']==1.,'one offset')
            heat.append(dict(side=m,K=k,best=[peak['second_rows'],peak['second_cols']],
                  ratio=peak['ratio'],level=peak['score'],sms=peak['sms'],case=peak['case'],
                  mean_ratio=float(np.mean([r['ratio']for r in d]))))
    splits=[]
    for m in (8,10,12):
        for k in (8,16,32):
            d=[r for r in rows if r['figure']==10 and r['users']==k and
               r['first_rows']*r['first_cols']+r['second_rows']*r['second_cols']==m*m]
            need(len(d)==m+2,'two allocation schemes')
            peak=max(d,key=lambda t:t['score'])
            splits.append(dict(total=m*m,K=k,scheme=peak['split'],elements=peak['second_rows']*peak['second_cols'],
                  best=peak['score'],baseline=peak['sms_total'],case=peak['case'],
                  gain=peak['score']/peak['sms_total']))
    return dict(heat=heat,splits=splits)


def compute(folder=None):
    configs=read(COMM/'configurations.json')
    ref=read(COMM/'preprint/references.json')
    old=read(COMM/'preprint/assessment.json')['rows']
    targets={(a['v1']+1,a['point']):a for a in old}
    groups={k:load(k,folder)for k in ordering(configs)}
    z,totals=summarize(groups)
    stats={};small={};tables={}
    for name,swap in [('columns',False),('rows',True)]:
        rows=[]
        for t in configs:
            fig=t['figure']
            if fig<9:
                small[f'{name}-{fig}']=beam_panel(t,z,ref['angles'][fig-7],swap)
                continue
            readout=targets[fig,t['point']]
            need((t['first'],t['second'],t['K'])==(readout['first'],readout['second'],readout['K']),'physical axes')
            rows.append(entry(t,z,readout,swap))
        tables[name]=table(rows)
        stats[name]=dict(errors=describe(rows),**best_by_size(rows))
    extend=[]
    for i in range(7,13):
        for j in range(1,13):
            a=key([12,12],[i,j],8);c=key([12,12],[0,0],8)
            extend.append(dict(rows=i,cols=j,score=z[a]['score'],base=z[c]['score'],ratio=z[a]['score']/z[c]['score']))
    return dict(groups=totals,results=stats,extra=extend),small,tables


def main():
    from compare import same,tabular
    q,r,t=compute()
    a=HERE/'communications-summary.json'
    same(q,read(a),'communications')
    b=read(HERE/'patterns.json')
    for k,v in r.items():
        need(np.allclose(v['values'],b[k]['values'],rtol=1.e-9,atol=1.e-11),'beam pattern')
        need(abs(v['mae']-b[k]['mae'])<1.e-10,'pattern comparison')
    for k,txt in t.items():
        tabular(txt,HERE/f'comm-{k}.csv')
    print(q['groups'])
    return q


if __name__=='__main__':main()
