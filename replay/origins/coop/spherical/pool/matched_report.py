"""Equal-opportunity geometry comparisons from the solved states."""
from collections import Counter
import argparse
import json
from pathlib import Path
import math
import statistics
from matched import (np,bank,input_rows,proposals,groups,layouts,METHODS,STEPS,explicit,
                     need,maximum,HERE,TARGET,SAFETY)
from transfer import ROOT,load
from score import name,chart
from wave_report import matching,designs,quantities,table


def validate(group,settings,inputs):
    first=group['cases'][0]
    need(group['attempts']==STEPS and [settings[k].fields()for k in group['cases']]==group['settings'],
         'family parameters')
    labels=group['labels']
    expected=[(u,v) for u,v in proposals(settings,first,inputs)if u[2]in METHODS]
    initial=[list(u)for u,v in expected]
    order=[(k,n)for k in group['cases']for n in METHODS]
    need(labels==initial+[['local',k,n]for k,n in order] and len(initial)==60 and len(labels)==84,
         'same menu construction')
    need([(p['case'],p['method'])for p in group['points']]==order,'paired designs')
    new=[np.exp(1j*np.asarray(u['design']['endpoint']['angles']))for u in group['points']]
    phases=[p for _,p in expected]+new
    rows=[]
    for z in group['points']:
        key=z['case']
        n=z['method']
        before=z['design']
        left=before['first']
        all_scores=left+z['final']
        src=before['endpoint']
        out=z['endpoint']
        trace=before['steps']
        need(len(left)==60 and len(all_scores)==84 and trace['tried']<=2*STEPS and
             len(trace['path'])<=STEPS and sum(trace['counts'].values())==trace['tried'],
             'same stopping rule and caps')
        need(all(0.<r[0] and -1.e-9<=(r[1]-r[0])/max(1.,r[1])<=2.e-7 for r in all_scores),
             'all power prices')
        a=max(range(60),key=lambda i:left[i][0])
        b=max(range(84),key=lambda i:all_scores[i][0])
        need(labels[a]==before['start'] and labels[b]==z['chosen'] and
             left[a][0]==trace['start']['value'] and all_scores[b][0]==out['value'] and
             max(r[1]for r in all_scores)==z['upper'],'winning commands')
        seq=[left[a][0]]+[r[1]for r in trace['path']]
        need(all(i<j for i,j in zip(seq,seq[1:]))and seq[-1]==src['value'] and
             maximum(np.exp(1j*np.asarray(out['angles']))-phases[b])<1.e-12,'unchanged command')
        diff=max(explicit(settings[key],n,r)for r in (src,out))
        need(out['value']<=z['upper']+1.e-8 and
             (z['upper']-out['value'])/max(1.,z['upper'])<=2.e-7,'finite menu bracket')
        rows.append(dict(case=key,method=n,initial=left[a][0],local=src['value'],
               final=out['value'],upper=z['upper'],sum_rate=math.fsum(math.log2(1.+s)for s in out['sinr']),
               source=z['chosen'][0],setting=z['chosen'][1],policy=z['chosen'][2],
               trials=trace['tried'],accepted=len(trace['path']),exit=trace['exit'],
               local_pass=int(trace['end']['balanced']),final_pass=int(out['control']['balanced']),
               physical_error=diff))
    for n in METHODS:
        ordered=[q for q in rows if q['method']==n]
        for i,a in enumerate(ordered):
            for j,b in enumerate(ordered[i+1:],i+1):
                need(a['final']<=b['upper']+1.e-8 and
                     b['final']<=a['upper']*(j+1)/(i+1)+1.e-8,'both budget inequalities')
    return rows


def paired(data,states,cfgs):
    old=load(ROOT)
    full=load(HERE)
    points={(v['case'],v['method']):v for v in data}
    rows=[]
    for (fig,m,k,lat,n),a,b,x,y in matching(states):
        if fig!=11:continue
        u,v=points[a,m],points[b,m]
        need(x==u['final'] and y==v['final'],'minimum and terminal')
        x0,y0=[old[q]['methods'][m]['value']for q in (a,b)]
        xf,yf=[full[q]['methods'][m]['value']for q in (a,b)]
        # If controls are backed off by a common factor, each achieved SINR
        # retains at least this fraction of its measured value.
        lo=SAFETY*x/v['upper']
        hi=u['upper']/(SAFETY*y)
        need(lo<=x/y<=hi,'bounded ratio')
        rows.append(dict(multi=a,single=b,method=name(m),latitude=lat,rows=n,leo_db=k,limit=cfgs[b].limit,
          initial_ratio=x0/y0,larger_menu_ratio=xf/yf,multi_lower=x,multi_upper=u['upper'],
          single_lower=y,single_upper=v['upper'],minimum_ratio=x/y,ratio_low=lo,ratio_high=hi,
          sum_multi=u['sum_rate'],sum_single=v['sum_rate'],sum_ratio=u['sum_rate']/v['sum_rate'],
          full_minus_matched_M=xf-x,full_minus_matched_S=yf-y,multi_trials=u['trials'],single_trials=v['trials']))
    need(len(rows)==192,'matched architecture cases')
    return rows

def statistics_of(rows,pairs):
    v=dict(physical_endpoints=2*len(rows),roles=len(rows),total_first=60*len(rows),
        total_second=84*len(rows),trials=sum(q['trials']for q in rows),accepted=sum(q['accepted']for q in rows),
        starts=dict(Counter(r['exit']for r in rows)),final_pass=sum(q['final_pass']for q in rows),
        worst_replay=max(r['physical_error']for r in rows),
        worst_bracket=max((r['upper']-r['final'])/max(1.,r['upper'])for r in rows),
        largest_M=max(abs(r['full_minus_matched_M'])for r in pairs),
        largest_S=max(abs(r['full_minus_matched_S'])for r in pairs),
        count_changed=sum((u['minimum_ratio']>1.)!=(u['larger_menu_ratio']>1.)for u in pairs))
    for lat in (1.25,2.5):
        part=[u for u in pairs if u['latitude']==lat]
        need(len(part)==96,'latitude comparisons')
        v[str(lat)]=dict(multisat=sum(u['ratio_low']>1. for u in part),
            single=sum(u['ratio_high']<1. for u in part),
            sum_multisat=sum(u['sum_ratio']>1. for u in part),
            median=statistics.median(u['minimum_ratio']for u in part),
            low=min(u['minimum_ratio']for u in part),high=max(u['minimum_ratio']for u in part))
    return v


def products(folder=TARGET):
    cfgs=bank()
    blocks=layouts(cfgs)
    inputs=input_rows('joint')
    choices={}
    rows=[]
    for i,group in enumerate(groups(folder)):
        need(group['id']==i and group['cases']==blocks[i],'family membership')
        rows.extend(validate(group,cfgs,inputs))
        for z in group['points']:
            key=z['case']
            d=choices.setdefault(cfgs[key],dict(id=int(key[1:]),methods={}))
            d['methods'][z['method']]=z['endpoint']
    pairs=paired(rows,choices,cfgs)
    stats=statistics_of(rows,pairs)
    points=[quantities(cfg,choices[cfg],f,x,n) for f,x,cfg in sorted(designs(),key=lambda v:v[:2])
             if f in (11,12)for n in METHODS]
    need(len(points)==384 and len(choices)==120 and len(rows)==240,'fairness and sum rates')
    files={}
    for fig in (11,12):
        text=chart(fig,points)
        need('JOINT PHASE SEARCH' in text,'strategy caption')
        files[f'figure-{fig}.svg']=text.replace('JOINT PHASE SEARCH','MATCHED PHASE SEARCH')
    files.update({'curves.csv':table([dict(r,scheme=name(r['scheme']))for r in points]),
        'comparisons.csv':table(pairs),'effort.csv':table(rows),
        'assessment.json':json.dumps(stats,indent=2,allow_nan=False)+'\n'})
    return files


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--new',type=Path)
    args=parser.parse_args()
    for k,body in products(args.new or TARGET).items():
        if args.new:
            with (args.new/k).open('xb')as f:f.write(body.encode('utf8'))
        else:need((TARGET/k).read_text('utf8')==body,k)
    print('Rechecked 480 matched endpoints, 192 paired comparisons and both physical plots.')

