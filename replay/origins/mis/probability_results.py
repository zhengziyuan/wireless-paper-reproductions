"""Compare continuous, rounded and exact schedules at the same phases."""
import numpy as np
from aperture import need,HERE,read,squared
from relaxed import Probability,dimensions,ROWS,BUDGET,STAGES,SNR,temperature,verify_batch
from comm_grid import key,load
from comm_report import table
from compare import tabular


def check_initial(model,q):
    """Regenerate keyed starts and directly evaluate all physical shifts."""
    candidates=model.initial(q['first'],q['last'])
    Y=model.view(candidates)
    need(np.max(abs(np.sum(Y*Y,axis=2)-4.))<1.e-11,'initial mass')
    t=model.array
    for u,row in zip(candidates,q['records'],strict=True):
        phi,theta=t.angles(u[:t.size])
        G=squared(t.response(phi,theta))
        need(abs(G.max(axis=1).min()-row['initial'])<1.e-8,'keyed physical start')


def study(root=HERE,records_only=False):
    groups={h:[]for h in ROWS}
    for path in sorted((root/'probability').glob('h*.json')):
        q=read(path)
        groups[q['rows']].append(q)
    designs={}if records_only else {k:v for g in ('fixed','splits')
                    for k,v in load(g,root/'communications').items()}
    results=[];pairs=[]
    for h,group in groups.items():
        model=Probability(h)
        model.finite()
        rows={}
        for q in sorted(group,key=lambda z:z['first']):
            verify_batch(q)
            check_initial(model,q)
            for row in q['records']:
                seed=row['seed']
                need(seed not in rows,'distinct starts')
                rows[seed]=row
        need(set(rows)==set(range(BUDGET)),'full budget')
        z=[rows[j]for j in range(BUDGET)]
        m=[y['last']for y in z]
        stats={}
        for k in ('continuous','rounded','exact','retained'):
            values=SNR*np.array([y[k]for y in m] if k!='retained' else [r['retained']for r in z])
            stats[k+'_mean']=float(np.mean(values))
            stats[k+'_max']=float(np.max(values))
        # Earlier endpoints use the last accepted stage if a run has
        # already stopped. The seeds are ordered by index, never by score.
        endpoint=SNR*np.array([y['exact']for y in m])
        def through(j):
            return SNR*np.array([r['exact_trace'][min(j,r['last_stage'])-1]for r in z])
        ten,at_floor=through(10),through(25)
        need(temperature(24)>temperature(25)==temperature(STAGES),'first floor stage')
        stats.update(exact_q10=float(np.quantile(endpoint,.1)),
            exact_median=float(np.median(endpoint)),exact_q90=float(np.quantile(endpoint,.9)),
            exact_first10_best=float(np.max(endpoint[:10])),
            exact_first50_best=float(np.max(endpoint[:50])),
            exact_first100_best=float(np.max(endpoint[:100])),
            exact_stage10_mean=float(ten.mean()),exact_stage25_mean=float(at_floor.mean()),
            exact_beyond_floor_mean=float(np.mean(endpoint-at_floor)),
            exact_beyond_floor_up=int((endpoint-at_floor>1.e-8).sum()),
            exact_beyond_floor_down=int((endpoint-at_floor< -1.e-8).sum()))
        user=key(*dimensions(h))
        fixed=designs[user]if not records_only else None
        delta=SNR*np.array([v['exact']-v['rounded']for v in m])
        changes=SNR*np.array([r['retained']-r['last']['exact']for r in z])
        final=np.bincount([r['last_exit']for r in z],minlength=3)
        stages=[stage for q in group for stage in q['history']]
        initial_stage=[q['history'][0]for q in group]
        def warm(name):
            return float(sum(s['n']*s['average'][name]for s in initial_stage)/BUDGET)
        # Decompose smoothed progress from the second attempt onward.
        # Its entry value uses the previous phases at the new temperature.
        thermal=motion=0.
        for batch in group:
            for j,t in enumerate(batch['history'][1:],start=1):
                prior=[r['smooth_trace'][j-1]for r in batch['records']if len(r['smooth_trace'])>j]
                change=t['entry']-float(np.mean(prior))
                step=t['average']['smooth']-t['entry']
                bound=(temperature(j)-temperature(j+1))*np.log(8.)
                need(len(prior)==t['n'] and -1.e-8<=change<=bound+1.e-8 and
                     step>=-1.e-8,'separate annealing and phase/schedule changes')
                thermal+=change*t['n']
                motion+=step*t['n']
        first_zero=[r['zero']for r in z if r['zero']]
        norms=[r['norm_trace'][r['last_stage']-1]for r in z]
        ex=np.sum([a['exits']for a in z],axis=0)
        need(ex.sum()==sum(e['n']for q in group for e in q['history']),'termination sum')
        results.append(dict(case=user,rows=h,count=len(m),plot_slot=10-h,legacy_slot=28-h,**stats,
            exact_gt_rounded=sum(y['exact']-y['rounded']>1.e-6 for y in m),
            rounded_lt_continuous=sum(y['continuous']-y['rounded']>1.e-6 for y in m),
            ever_zero=sum(r['zero']>0 for r in z),stop_before_cap=sum(0<r['stop']<STAGES for r in z),
            gradient=int(ex[0]),iteration_limit=int(ex[1]),line_search=int(ex[2]),
            rejected_at_cap=sum(r['stop']==STAGES for r in z),
            accepted_all=sum(r['stop']==0 for r in z),
            previous_best=sum(r['stage']<r['last_stage']for r in z),
            retained_gt_last=int((changes>1.e-8).sum()),
            last_gradient=int(final[0]),last_limit=int(final[1]),last_line=int(final[2]),
            accepted_no_move=sum(s['no_move']for s in stages),
            accepted_temperature_only=sum(s['new_temperature_only']for s in stages),
            attempts=int(ex.sum()),calls=sum(r['calls']for r in z),
            annealing_gain=SNR*thermal/BUDGET,within_stage_gain=SNR*motion/BUDGET,
            first_stage_rounded=SNR*warm('rounded'),first_stage_exact=SNR*warm('exact'),
            first_stage_fractional=warm('fractional'),first_stage_disagreeing_users=warm('off'),
            last_fractional=float(np.mean([v['fractional']for v in m])),
            last_disagreeing_users=int(sum(v['off']for v in m)),
            last_gradient_median=float(np.median(norms)),
            first_zero_median=float(np.median(first_zero))if first_zero else None,
            steps=sum(r['steps']for r in z),
            reassignment_mean=float(delta.mean()),
            reassignment_se=float(delta.std(ddof=1)/np.sqrt(len(delta))),
            reassignment_max=float(delta.max()),retention_mean=float(changes.mean()),
            reduced_peak=fixed['score']if fixed else None,
            reduced_count=fixed['screening']['count']if fixed else None))
        for j in range(BUDGET):
            y=rows[j];v=y['last']
            pairs.append(dict(case=user,rows=h,index=j,
                initial=SNR*y['initial'],continuous=SNR*v['continuous'],rounded=SNR*v['rounded'],
                exact=SNR*v['exact'],retained=SNR*y['retained'],fractional=v['fractional'],different=v['off'],
                first_zero=y['zero'],stage_best=y['stage'],first_rejected=y['stop'],final_gradient=norms[j],
                rechecked_gradient=v['gradient'],retained_gradient=y['norm_trace'][y['stage']-1]if y['stage']else None,
                gradient=y['exits'][0],iteration_limit=y['exits'][1],line_search=y['exits'][2],
                last_stage=y['last_stage'],last_mu=y['mu'],retained_mu=y['retained_mu'],
                first_rejected_mu=temperature(y['stop'])if y['stop']else None,
                last_exit=y['last_exit'],retained_exit=y['retained_exit'],
                steps=y['steps'],calls=y['calls'],reassignment_gain=float(delta[j]),
                retention_gain=float(changes[j]),exact_stage10=float(ten[j]),
                exact_stage25=float(at_floor[j])))
    return dict(summary=results,table=table(results),detail=table(pairs))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records-only',action='store_true',
                        help='audit all 1,000 starts without the separate comparison bank')
    options=parser.parse_args()
    q=study(records_only=options.records_only)
    if not options.records_only:
        for k,name in [('table','probability.csv'),('detail','probability-by-start.csv')]:
            tabular(q[k],HERE/name)
    for r in q['summary']:print(r['case'],r['count'],r['exact_gt_rounded'])
