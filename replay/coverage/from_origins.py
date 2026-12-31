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
                9:('A separate 20-element archive has a different gain scale. Only ordinal comparisons are shown.','sweeps')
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
        paths.extend([f'figure-{n:02d}.svg','README.md'])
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
    if not extra:return row
    return (mode,unit,count,total,gates,note+' '+' '.join(extra),todo,
            [*files,*[(folder,name)for name in paths]])
