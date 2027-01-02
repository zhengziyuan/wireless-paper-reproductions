"""Reliability versus time allocation in the fixed-direction design."""
import json
import math
from corrected_rows import write_table
from corrected_figures import top,series,scale,axis,footer,STAT,BLUE,MUTED,INK
from tail_study import input_set,review,FOLDER,HERE,need,np,TARGET,HIGH


def chart(rows):
    h=1160
    c=top(h,'10c    |    Limiting the risk of dropping below +3 dB',
          'Power adjustment at fixed directions    /    Conditional outage below 10%    /    1,000 test frames per setting',STAT)
    c.label(35,152,'Columns give satellite Rician factors. Rates include time spent waiting. Units are bit/s/Hz per frame.',15,INK)
    for j,(head,col,error)in enumerate([('Hotspot sum rate','net','se'),
             ('Change in sum rate','difference','paired_se'),('Lowest user average','minimum',None)]):
        bounds=[r[col]+d*1.96*(r[error] if error else 0.)for d in [-1,1]for r in rows]
        y=scale(bounds)
        for i,k in enumerate([0,10,20]):
            t=[r for r in rows if r['db']==k]
            loc=79+369*i
            xy=axis(c,loc,216+256*j,282,146,f'{k} dB    /    {head}',range(1,7),y,'Hotspot users',(.8,6.2))
            for method in STAT:
                data=[(r['U'],r[col],r[error]if error else 0.)for r in t if r['method']==method]
                need(len(data)==6,'sweep')
                series(c,xy,method,data,se=bool(error))
            if j==2:
                c.line(loc,949,loc+282,949)
                for q in t:
                    if q['method']!='AO':continue
                    c.label(xy[0](q['U']),976,f"{q['original_slots']} → {q['slots']}",13,BLUE,'middle')
                c.label(loc+141,1004,'Slots per frame, original → adjusted',14,MUTED,'middle')
    c.label(35,1051,'The bottom row reports the lowest mean across protected users. Each user gets one of the indicated number of slots.',15,INK)
    return footer(c,h,'Changes use the original moment-based schedule on the same 1,000 channel draws. Whiskers show ±1.96 standard errors.',
        'Only the scheduled users receive the outage guarantee. Splitting a group changes the service contract and duty cycle.')


def results(folder=HERE):
    t=[];users=[];effects=[]
    rtol=0.;errors=[];depths=[];calls=[];status=[0,0]
    for i in range(18):
        q=json.loads((folder/'reliability'/f'design-{i:02}.json').read_bytes())
        need(q['scene']==i and q['U']==i%6+1 and q['db']==10*(i//6) and q['target']==HIGH,'scene')
        need(len(q['derivatives'])==3 and q['chance']==TARGET,'coverage')
        for r in q['derivatives']:errors.extend(r['differences'])
        for a in q['trials']:
            for s in a['attempts'].values():
                status[int(s['solved'])]+=1
                depths.append(s['steps']);calls.append(s['calls'])
                if s['solved']:rtol=max(rtol,s['residual'])
        ref=review(q,input_set(i,folder))
        labels=dict(db=q['db'],U=q['U'],original_slots=len(q['source']),slots=len(q['slots']))
        for name,s in ref.items():
            z=q['rates'][name]
            for tag in ('original','net','delta'):
                for col in ('mean','se'):
                    need(abs(s[tag][col]-z[tag][col])<1.e-8,'means')
            for key in ('conditional','sample','frame_rates','samples'):
                need(np.max(abs(np.array(s[key])-z[key]))<1.e-7,'replay '+key)
            t.append(dict(**labels,method=name,original=s['original']['mean'],net=s['net']['mean'],
                          se=s['net']['se'],difference=s['delta']['mean'],paired_se=s['delta']['se'],
                          minimum=s['min_rate'],min_moment=s['min_moment'],outage_max=max(s['conditional']),
                          observed_max=max(s['sample']),duty=1/labels['slots']))
            for j,v in enumerate(s['conditional']):
                users.append(dict(**labels,method=name,user=j,duty=1/labels['slots'],outage=v,
                                  measured=s['sample'][j],rate=s['frame_rates'][j]))
        for a,b in [('AO','TwoStage'),('AO','NoRIS'),('TwoStage','NoRIS')]:
            x=np.asarray(ref[a]['samples'])-ref[b]['samples']
            effects.append(dict(**labels,method=a,baseline=b,change=float(x.mean()),
                                paired_se=float(x.std(ddof=1)/math.sqrt(len(x)))))
    need(len(users)==675 and len(t)==len(effects)==54,'all settings')
    summary=dict(configurations=18,scenarios_still_simultaneous=sum(r['slots']==1 for r in t if r['method']=='AO'),
               frames_split=sum(r['slots']>r['original_slots'] for r in t if r['method']=='AO'),
               slots=sum(r['slots']for r in t if r['method']=='AO'),
               power_solutions=status[1],attempts_without_return=status[0],
               max_depth=max(depths),function_calls=sum(calls),residual=rtol,
               directional_checks=len(errors),direction_error=max(errors),
               outage=max(v['outage']for v in users),sample=[min(v['measured'] for v in users),max(v['measured']for v in users)])
    return dict(rows=write_table(t),users=write_table(users),effects=write_table(effects),plot=chart(t),summary=summary)


def outputs(info):
    return {'reliable.csv':info['rows'],'reliable-users.csv':info['users'],
            'reliable-paired.csv':info['effects'],'reliable.svg':info['plot']}


if __name__=='__main__':
    a=results()
    for name,v in outputs(a).items():
        need((HERE/name).read_bytes()==v.encode('utf8'),name)
    print(a['summary'])
