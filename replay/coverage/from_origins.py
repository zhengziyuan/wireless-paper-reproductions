"""Add separate source-based studies while preserving every original population."""
from labels import HOT,COMM,SENSE,MA,ISAC,COOP
from scope import need


def attach(db,key,language,row):
    p,kind,n=key
    mode,unit,count,total,gates,note,todo,files=row
    paths=[]
    extra=[]
    if p==HOT and kind=='figure':
        folder='origins/hotspot'
        if n==10:
            a=db.read(folder,'statistical')['totals']
            b=db.read(folder,'checks')
            need(sum(r['match']for r in a.values())==50 and sum(r['available']for r in a.values())==51,
                 'recovered scoring')
            need(b['python']['attempts']==4950 and b['python']['passes']==4948
                 and b['matlab']['states']==165 and b['matlab']['trials']==165000,'corrected downlink')
            mode_extra=('4948 of 4950 starts met the revised stops.' if language=='python'else
                        'Independently evaluated 165 designs on 165000 channel trials.')
            extra.append('On the recovered layouts, 50 of 54 historical scores agree including 18 new direct controls. '+mode_extra)
            paths.extend(['README.md','historical.svg','corrected.svg','checks.json'])
            todo='Keep the three missing AO returns and the unresolved U=3 zero-dB reading separate from the receiver correction.'
        elif n in (2,4,5,8,9):
            a=db.read(folder,'instant')
            need(a['files']==174 and a['beams']['linked']==148 and a['numeric_matches']==47,'instantaneous archive')
            tag,chart={
                2:('7 of 10 available archive iteration readings agree.','cdf'),
                4:('The separate saved layouts use Rician ratios 15 and 99. Distinct history means match 47/48 readings.','users'),
                5:('The historical samples give 4/12 matching quantiles with different sample counts per method.','cdf'),
                8:('Recovered powers of two give 35/36 and 7/18 matching means on the available series.','sweeps'),
                9:('A separate 20-cell archive counts elements over the whole surface. Only ordinal comparisons are shown.','sweeps')
            }[n]
            extra.append(tag)
            paths.extend(['HISTORY.md',chart+'.svg'])
    if p==COOP and kind=='figure':
        folder='origins/coop'
        a=db.read(folder,'summary')
        b=db.read(folder,'matlab-standalone')
        need(a['ordinate_count']==1128 and sum(g['base']['n'] for g in a['differences'].values())==1128,
             'cooperative readings')
        need(b['points']==314 and b['methods']==3724 and b['aspect']['points']==96 and
             b['aspect']['methods']==192,'six-user downlink')
        new='updated/'
        u=db.read(folder+'/updated','audit')['groups']
        native=db.read(folder+'/updated','native')
        for tag,size in [('multi',960),('single',192)]:
            t=u[tag]
            need(t['endpoints']==native[tag]['methods']==size and not t['unresolved_selections']
                 and max(t['largest_power_fraction'],t['largest_gt_fraction'])<=1.000001
                 and max(native[tag]['standalone'])<5.e-4,'independent signed-angle controls')
        paths.extend([new+f'figure-{n:02d}.svg',new+'README.md',new+'audit.json',new+'native.json',
                      new+('clock-summary.csv' if n==13 else 'curves.csv'),
                      f'figure-{n:02d}.svg','README.md'])
        if n in (2,3,4,5):paths.append(new+'continuation.csv')
        if n!=13:
            extra.append('Revised figures use signed directions and new six-terminal solutions. '
                         'MATLAB evaluated 1152 designs independently.')
        else:extra.append('The revised timing study adds 120 groups of calls on the current host.')
        if n==13:
            g=db.read(folder,'grouped')
            reps=[z for q in g['measurements'] for v in q['methods'].values() for z in v['groups']]
            need(len(reps)==90 and min(min(z['wall_s'],z['cpu_s'])for z in reps)>=.5,'timer resolution')
            extra.append('The six-user Python study adds 90 groups, each spanning at least 0.5 s on both clocks. The results describe this host.')
            paths.extend(['grouped.json','timings.json'])
            todo='Keep grouped wall and CPU times separate from the historical host timings.'
        else:
            paths.extend(['comparison.csv','summary.json','SOURCES.md'])
            if language=='python':
                u=a['differences'][str(n)]
                units='bit/s/Hz'if n==12 else 'linear SINR'
                extra.append(f"The six-user study covers {u['base']['n']} readings. Mean absolute errors in {units} "
                             f"are {u['base']['mean']:.5g} on recovered angles and {u['signed']['mean']:.5g} on signed angles.")
            else:
                paths.append('matlab-standalone.json')
                extra.append('A separate six-user MATLAB replay evaluates 3,724 designs on 314 settings and 192 alternative single-satellite controls.')
            if n in (11,12):
                checks=a['aspect']['single_only'][str(n)]['AP-AO base_wide']
                need(checks['n']==(48 if n==11 else 24) and checks['peak']<.001,'aperture ablation')
                extra.append(f"With a 4 by 12 single-satellite array, all {checks['n']} adaptive readings agree within 0.001.")
                paths.append('aperture.svg')
                todo='Keep both aspect ratios. The recovered four-row sweep is evidence for a candidate layout.'
            elif n not in (4,5):
                todo='The six-user interpretation is confirmed for Figures 4 and 5. Other panels are conditional on retaining that layout.'
    if p==MA and kind=='figure':
        folder='origins/ma'
        chart=('convergence','power','factor','area','users','spatial','spatial','position','grid')[(n-3)//2]
        paths.extend([f'plots/{chart}.svg',f'curves/fig{n:02d}.csv',f'tables/fig{n:02d}.csv','GUIDE.zh.md','PROVENANCE.md'])
        extra.append('The separate revised series uses computed rates. The comparison table preserves the earlier estimator and labels each reference.')
        summary=db.read(folder,'comparisons')[str(n)]['all']
        need(summary['data']>=summary['count']>0 and summary['maximum']>=summary['mean_absolute']>=0,
            'movable-array readings')
        if language=='python':
            q=summary
            extra.append(f"The recovered-input experiment has {q['data']} numerical entries. "
                f"On the {q['count']} with readings, mean absolute error is {q['mean_absolute']:.5g} "
                f"and the maximum is {q['maximum']:.5g} bit/s/Hz.")
            paths.append('comparisons.json')
        else:
            a=db.read(folder+'/checks','matlab-historical')
            b=db.read(folder+'/checks','matlab-refined')
            c=db.read(folder+'/checks','matlab-controls')
            need(a['n']==136 and b['n']==100 and c['grid_scores']==26000 and c['grid_error']<1.e-9,
                 'movable-array controls')
            if n<13:
                extra.append('The MATLAB audit of the recovered arrays covers 136 historical and 100 revised designs across settings, separately from these original counts.')
                paths.extend(['checks/matlab-historical.json','checks/matlab-refined.json'])
            elif n>=19:
                extra.append('The additional MATLAB test covers 26,000 grid scores across both antenna counts.')
                paths.append('checks/matlab-controls.json')
            else:
                extra.append('Separate numerical controls check the channel law, position constraints and power. Each control has its own scope.')
                paths.extend(['checks/matlab-law.json','checks/matlab-controls.json'])
        if n in (3,4,5,6,11,12):
            paths.append('plots/validation.svg')
            todo='Keep the recovered 50 by 10 estimator separate from held-out layouts and 1,000 new slots per geometry.'
        if n in (19,20):
            todo='Distinguish geometry order, finite-sample antenna order and population score. A local grid result supplies a lower bound.'
    if p==ISAC and kind=='figure':
        folder='origins/isac'
        paths.extend([f'charts/revised-{n:02d}.svg','revised.csv','REVISED.md',f'charts/paper-{n:02d}.svg',f'charts/reuse-{n:02d}.svg',
             'weights.csv' if n==17 else 'panels.csv','RESULTS.md','METHOD.md'])
        extra.append('The revised curves add a search through feasible designs on the same channel, scored under the receiving utility.')
        extended='origins/isac-polish'
        fresh=db.read(extended,'summary')['all']
        need(fresh['n']==16210==fresh['stops']+fresh['caps']+fresh['stalls'] and fresh['stops']==15609,
             'added search budget')
        files=[*files,*[(extended,s)for s in ('RESULTS.md','axes.csv','rescan-axes.csv','summary.json')]]
        extra.append('Additional tests refine all 16,210 transferred states and rescore feasible candidates after refinement.')
        a=db.read(folder,'statistics')['stops']['main']
        b=db.read(folder,'matlab')['main']
        need(a['n']==39000==a['joint_stop']+a['joint_cap']+a['joint_stall'] and
             b['checked']==450 and b['count']==45000,'ISAC study populations')
        if language=='matlab':
            extra.append('In a separate experiment MATLAB independently re-evaluates all 45,000 main and rear-response designs. A portable subset covers one draw per configuration.')
            paths.extend(['matlab.json','native_review.m'])
        else:
            if n==17:
                extra.append('The new trade-off sweep covers 37 weights for each of six designs, with and without sharing feasible candidates.')
            else:
                v,=[x for x in db.read(folder,'agreement')if x['figure']==n]
                need(v['figure']==n and v['n']>0,'reference order')
                extra.append(f"On {v['n']} preprint readings, the new independent means have absolute error {v['mae'][1]:.5g} on average. "
                    f"{v['in_reading_band'][1]} fall in the narrow digitization bands.")
                paths.append('agreement.json')
            if n in (8,9,10):
                extra.append('The archived fixed-array, fixed-RIS values reproduce five separate readings here using the first 100 draws.')
                paths.append('historical.json')
        todo='Keep the independent designs, feasible transfers and archived fixed-array results distinct. A residual stop alone cannot validate an ordinate.'
    if not extra:return row
    return (mode,unit,count,total,gates,note+' '+' '.join(extra),todo,
            [*files,*[(folder,name)for name in paths]])
