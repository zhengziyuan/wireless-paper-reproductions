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
    if not extra:return row
    return (mode,unit,count,total,gates,note+' '+' '.join(extra),todo,
            [*files,*[(folder,name)for name in paths]])
