"""Test a six-user interpretation without replacing the U=2 reference run."""
from compare import (HERE, SCHEMES, LANES, load, aggregate, require, paired,
                     key, distance, check, check_csv)


def condition(per, journal):
    """Use only same-label, same-ordinal, previously solved U=6 states."""
    rows=paired(per,journal)
    data={key(r):r for r in rows}
    vectors={key(r):r for r in per['rows']}
    conditional=[]
    for db,source in [(20,4),(0,5)]:
        for method,a,b in [('AP-AO','M_AP','M-AP'),('MR-TTS-TS','M_MR_TTS_TS','M-MR')]:
            for j in range(12):
                origin=data[source,method,j]
                original=vectors[source,method,j]
                line=data[11,f'{a}_kL{db}',j]
                rate=data[12,f'{b},{db}dB',j]
                require(origin['x']==line['x']==rate['x'] and origin['users']==6 and line['users']==rate['users']==2,
                        'invalid conditional match')
                row=dict(source=source,method=method,ordinal=j,nominal_INR=origin['x'],
                         observed_min=origin['reading'],observed_11=line['reading'],observed_12=rate['reading'])
                for lang in LANES:
                    row[lang+'_u6_min']=min(original[lang])
                    row[lang+'_u6_sum']=aggregate(12,original[lang])
                    row[lang+'_u2_min']=line[lang]
                    row[lang+'_u2_sum']=rate[lang]
                conditional.append(row)
    require(len(conditional)==48,'MSC transfer count')
    checks=[]
    # The 0.06 marker in Fig. 4 rounds to -12.2 dB. Do not solve for x
    # or interpolate to the differently rounded value in the parameter table.
    for a,b,c in [(4,6,10),(5,7,8)]:
        for i,m in enumerate(SCHEMES):
            u=data[a,m,5]
            v=data[b,m,4]
            require(u['x']==0.06 and v['x']==25,'fixed cross-section')
            checks.append(dict(figure=b,method=m,ordinal=4,x=25,reading=v['reading'],
                               target=u['reading'],difference=v['reading']-u['reading']))
            if i<3:
                for j in range(15):
                    w=data[c,m,j]
                    checks.append(dict(figure=c,method=m,ordinal=j,x=w['x'],reading=w['reading'],
                                       target=u['reading'],difference=w['reading']-u['reading']))
    require(len(checks)==106,'fixed cross-section count')

    gap=max(abs(r['observed_min']-r['observed_11']) for r in conditional)
    extra={}
    for k in (6,7,8,10):
        for group in ('TS','other'):
            selected=[abs(r['difference']) for r in checks
                      if r['figure']==k and r['method'].endswith('-TS')==(group=='TS')]
            if selected:
                extra[f'{k}_{group}']=dict(count=len(selected),max_abs=max(selected))
    stats=dict(count=len(conditional),journal_MSC_repeat_max_abs=gap,
               nominal_cross_sections=extra,conditional_only=True,replaced_U2=False,reference_pass=False)
    for lane in LANES:
        v={}
        for name,fig in [('min',11),('sum',12)]:
            for users in (2,6):
                keyname=f'{lane}_u{users}_{name}'
                ref=f'observed_{fig}'
                paired_rows=[dict(r,x=r['nominal_INR'],method=r['method']+(' 20 dB' if r['source']==4 else ' 0 dB'))
                             for r in conditional]
                v[f'fig{fig}_u{users}']=distance(paired_rows,keyname,ref)
        stats[lane]=v
    return stats,conditional,checks


if __name__=='__main__':
    stats,conditional,checks=condition(load('per-user.json'),load('journal.json'))
    check(stats,load('conditional.json'))
    check_csv(conditional,HERE/'conditional-msc.csv')
    check_csv(checks,HERE/'cross-sections.csv')
    print('Checked 48 MSC pairs and 106 nominal cross-sections. U=6 outside Figs. 4/5 remains conditional.')
