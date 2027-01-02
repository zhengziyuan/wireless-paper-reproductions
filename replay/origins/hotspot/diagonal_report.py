"""One-factor phase ablation, always separate from the saved histories."""
import csv
import io
from diagnose_ao import *


def read(p):return json.loads(p.read_bytes())


def pack(rows):
    z=io.StringIO()
    out=csv.DictWriter(z,fieldnames=list(rows[0]),lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    return z.getvalue()


def population(z):
    t=z['trials']
    w=t[z['best']['seed']]
    n=sum(r['steps']for r in t)
    return dict(n=len(t),iterations=n,chosen=w['seed'],mean=float(np.mean([r['terminal']for r in t])),
        best=w['terminal'],best_unit=w['rate'],best_post=w['synchronized'],best_post_unit=w['noise_included'],
        best_min=w['protected'],all_protected=sum(r['protected']>=.5-1.e-6 for r in t),
        mean_post=float(np.mean([r['noise_included']for r in t])),
        phase_stationary=sum(r['passive_pass']for r in t),accepted=sum(r['accepted']for r in t),
        noise_decreases=sum(r['noise_declines']for r in t),
        last_move=sum(abs(r['unit'][-1]-r['unit'][-2])>1.e-5 for r in t),
        max_mismatch=max(r['max_objective_error']for r in t),
        max_dual_gap=max(r['max_dual_gap']for r in t),
        max_violation=max(r['max_violation']for r in t),
        multi_total=sum(r['max_power_inactive']>1 for r in t))


def contrast(q,label):
    a,b=[np.array([r[label]for r in q[v]['trials']])for v in VARIANTS]
    d=b-a
    avg=float(d.mean());se=float(d.std(ddof=1)/np.sqrt(len(d)))
    return dict(metric=label,mean=avg,SE=se,lo=avg-1.96*se,hi=avg+1.96*se,
        median=float(np.median(d)),better=int(sum(d>1.e-7)),worse=int(sum(d< -1.e-7)),
        maximum=float(d.max()),minimum=float(d.min()))


def tables(root=ROOT):
    scenes=read(root/'scenes.json')
    comparison=read(root/'statistical.json')['comparisons']
    rows=[];effects=[];worst=0.
    for i,(u,db)in enumerate(CASES):
        q=read(root/'diagonal'/f'case-{i:02d}.json')
        need((q['U'],q['db'])==(u,db),'layout order')
        worst=max(worst,verify(scenes[u-1],q))
        [a]=[v for v in comparison if (v['U'],v['db'],v['scheme'])==(u,db,'AO')]
        need((a.get('returned') is None)==(u==5),'archived AO availability')
        for v in VARIANTS:
            z=population(q[v])
            d=z['best']-a['reference']
            rows.append(dict(U=u,db=db,taps=v,saved=a.get('returned'),reading=a['reference'],error=d,
                             allowance=a['allowance'],inside=abs(d)<=a['allowance'],**z))
        for label in ['terminal','synchronized','noise_included','protected']:
            effects.append(dict(U=u,db=db,**contrast(q,label)))
    summary={}
    for v in VARIANTS:
        t=[r for r in rows if r['taps']==v]
        a={k:sum(z[k]for z in t)for k in ['n','iterations','phase_stationary','accepted','noise_decreases',
                                            'last_move','all_protected','multi_total']}
        a.update({k:max(z[k]for z in t)for k in ['max_dual_gap','max_violation','max_mismatch']})
        a.update(within=sum(r['inside']for r in t),MAE=float(np.mean([abs(z['error'])for z in t])),
                 missing_inside=sum(r['inside']for r in t if r['saved']is None))
        summary[v]=a
    for label in ['terminal','synchronized','noise_included','protected']:
        z=[t for t in effects if t['metric']==label]
        summary[label]=dict(better=sum(t['better']for t in z),worse=sum(t['worse']for t in z),
             mean=float(np.mean([t['mean']for t in z])),positive=sum(t['lo']>0 for t in z),
             negative=sum(t['hi']<0 for t in z),favorable=sum(t['mean']>0 for t in z))
    return dict(summary=summary,states=pack(rows),effects=pack(effects)),worst


if __name__=='__main__':
    result,err=tables()
    for f in ['states','effects']:
        need((ROOT/f'diagonal-{f}.csv').read_text(encoding='utf8')==result[f],f)
    need(result['summary']==read(ROOT/'diagonal-summary.json'),'conclusions')
    print(err,result['summary'])
