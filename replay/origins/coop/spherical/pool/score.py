"""Cross-resource comparison at fixed physics. No numerical curve is an input."""
import argparse
from collections import Counter,defaultdict
import json
import math
from pathlib import Path
import statistics as st
from transfer import (AP,STAT,FAST,COHERENT,ROOT,HERE,TOL,STEPS,bank,same,load,need,
                      proposals,input_rows,groups,maximum,np)
from verify_exact import decode,Channel,fields,finite
from exact_tables import series,table,layouts,strategies
from audit import compare,decreases,older,EPS
from wave_report import matching


def check_first(rows,base):
    marks=[]
    for key,r in rows.items():
        for label,m in r['methods'].items():
            seq=r['history'][label]['trials']
            top=max(seq,key=lambda a:a['value'])
            need(m['value']==top['value'] and m['control']['seed']==top['seed'],'first winner')
            saved=base[key]['methods'][label]
            trace=base[key]['history'][label]['power']
            for t,rec in zip(seq,saved['control']['trials'],strict=True):
                a,=[s for s in trace if s[0]==t['seed'] and s[1]==1]
                need(t['seed']==rec['seed']and abs(t['value']-a[2])<=1.e-8 and
                     abs((t['upper']-t['value'])/max(1.,t['upper'])-a[3])<1.e-8,'refresh match')
                marks.append(dict(case=key,policy=label,seed=t['seed'],first=t['value'],
                    upper=t['upper'],second=rec['value'],angle_pass=int(t['passed']),
                    chosen_first=int(t['seed']==top['seed']),
                    chosen_second=int(t['seed']==saved['control']['winner']),
                    first_minus_second=t['value']-rec['value']))
    need(len(marks)==1008,'both MR passes')
    return marks


def check_tuples(all_rows,cfgs):
    errors=defaultdict(list)
    for key,cfg in cfgs.items():
        raw,_=fields(cfg,'sphere')
        direct=[Channel(cfg,d,raw)for d in (False,True)]
        corr,_=finite(cfg)
        for name,data in all_rows.items():
            r=data[key]
            need(r['stage']==name,'candidate archive')
            for method,m in r['methods'].items():
                u,v,w,z=decode(m,r['methods'],method,cfg,direct,corr)
                err=max(maximum(u-m['sinr']),abs(min(u)-m['value']),abs(v-m['upper']),
                        maximum(w-m['power']),abs(z-m['gt']))
                gap=(v-min(u))/max(v,1.)
                need(m['certified']and err<1.e-6 and max(w)<=cfg.power+1.e-7
                     and z<=cfg.limit+1.e-8 and abs(m['gap']-gap)<=1.e-7
                     and min(u)>0 and -1.e-8<=gap<=TOL+1.e-8,
                     (key,name,method,'receiver check'))
                errors[name].append(float(err))
    return {name:{'records':len(values),'maximum':max(values)}for name,values in errors.items()}


def recollect(d,offers,method,point):
    """Count candidates and verify their roles, value ranges and chosen index."""
    rows=d['screen']
    need(len(rows)==len(offers),'common pool')
    u=max(rows,key=lambda r:r[3])
    need(d['pick']==u[:3] and d['best']['value']==u[3]and d['best']['upper']==u[4],
         'winner and price')
    need(d['max_upper']==max(v[4]for v in rows)and
         abs(point['value']-d['best']['value'])<1.e-9,'best value')
    for v,opt in zip(rows,offers,strict=True):
        need(tuple(v[:3])==opt and -1.e-9<=(v[4]-v[3])/max(v[4],1.)<=TOL,
             ('fixed-phase bound',opt,method))
    return len(rows)


def joint_stats(cfgs,sources,final):
    paths=[];selected=[]
    for tag,cfg in cfgs.items():
        joint=sources['joint'][tag]
        result=final[tag]
        need(set(result['offers'])==set(joint['search'])==set(groups(cfg)),'strategy set')
        angles=dict(proposals(cfgs,tag,sources))
        early=[k for k in angles if k[0]!='joint']
        for method in groups(cfg):
            method0=sources['finite'][tag]['methods'][method]
            own=method0['value']
            first=None if method==AP else sources['first'][tag]['methods'][method]['value']
            at=joint['methods'][method]
            p=joint['offers'][method]
            hist=joint['search'][method]
            start=hist['start']['value']
            stop=at['value']
            count=recollect(p,early,method,hist['start'])
            need(start>=max(own,first or 0.)-TOL*max(1.,start),'retained initial')
            rates=[start]+[z[1]for z in hist['path']]
            need(all(b>a for a,b in zip(rates,rates[1:])) and rates[-1]==stop
                 and hist['end']==at['control']and hist['start']==p['best'],'accepted history')
            c=hist['counts']
            need(sum(c.values())==hist['tried']<=2*STEPS and
                 len(hist['path'])==c.get('accept',0)<=STEPS and
                 len(hist['exceptions'])==c.get('failed',0)+c.get('gap',0),'cost')
            paths.append(dict(case=tag,method=method,candidates=count,baseline=own,first=first,
                model=p['pick'][0],source=p['pick'][1],strategy=p['pick'][2],
                start=start,max_upper=p['max_upper'],local=stop,local_gain=stop-start,
                gain_over_prices=stop-p['max_upper'],reason=hist['exit'],trials=hist['tried'],
                accepted=c.get('accept',0),rejected=c.get('reject',0),failures=c.get('failed',0),
                unclosed=c.get('gap',0),changes=hist['changed'],gradient=hist['end']['gradient'],
                ap_block=hist['end']['block'],balanced=int(hist['end']['balanced'])))
            t=result['methods'][method]
            f=result['offers'][method]
            count=recollect(f,list(angles),method,t)
            need(maximum(np.exp(1j*np.array(t['angles']))-angles[tuple(f['pick'])])<1.e-12,
                 'final phase copied without rescaling')
            v=t['value']
            need(v>=stop-TOL*max(1.,stop) and v<=f['max_upper']+1.e-7,
                 'fixed command at current budget')
            if not cfg.single and method!=AP:
                pa=result['methods'][method[:-2]+'PA']
                need(v>=pa['value']-TOL*max(1.,v),'entered AP phase')
            selected.append(dict(case=tag,method=method,candidates=count,baseline=own,start=start,
                local=stop,final=v,model=f['pick'][0],source=f['pick'][1],strategy=f['pick'][2],
                fixed_upper=t['upper'],set_upper=f['max_upper'],set_gap=(f['max_upper']-v)/max(1.,v),
                peak_w=max(t['power']),gt=t['gt'],gain=v-own,gain_fraction=(v-own)/own,
                addition=v-stop,gradient=t['control']['gradient'],ap_block=t['control']['block'],
                balanced=int(t['control']['balanced'])))
    need(len(paths)==len(selected)==552,'phase methods')
    return paths,selected


def name(m):
    return {AP:'AP-Joint',STAT:'MR-S-Joint',FAST:'MR-TTS-Joint'}.get(m,m)


def assess_arch(cfgs,old,new):
    """Pair both metrics even where Figure 12 only displays one latitude."""
    by_key={c:old[k] for k,c in cfgs.items()}
    def number(d,k,m,minimum):
        v=d[k]['methods'][m]['sinr']
        if minimum:return min(v)
        return math.fsum(math.log2(1.+x) for x in v)
    pairs=[]
    for (fig,m,leo,lat,n),a,b,_,_ in matching(by_key):
        if fig!=11:continue
        need(a.startswith('M') and b.startswith('S') and cfgs[a].ground_db==cfgs[b].ground_db,
             'paired physical conditions')
        for small in (True,False):
            x,y=(number(old,i,m,small)for i in (a,b))
            u,v=(number(new,i,m,small)for i in (a,b))
            pairs.append(dict(multi=a,single=b,method=name(m),leo_db=leo,limit=cfgs[b].limit,
                 latitude=lat,rows=n,metric='minimum'if small else 'sum_rate',
                 old_multi=x,old_single=y,old_ratio=x/y,new_multi=u,new_single=v,new_ratio=u/v))
    need(len(pairs)==384,'matched pairs')
    return pairs


def chart(fig,rows):
    src=(strategies if fig<=10 else layouts)(fig,[r for r in rows if r['figure']==fig])
    replacements=[('SIGNED DIRECTIONS','JOINT PHASE SEARCH'),
       ('50 W per satellite','50 W cap per satellite'),
       ('48 transmit elements and 150 W total','48 transmit elements and 150 W total budget'),
       ('AO alternates beams and phases. PA reuses the adaptive phases. TS designs phases in two stages. Each direct baseline omits the RIS.',
        'Joint uses a common command set and refits power for every budget. PA uses the selected adaptive phases. Direct omits the RIS.'),
       ('Adaptive AO','Adaptive joint'),('Two-timescale TS','Two-timescale joint'),
       (' · AO',' · Joint'),(' · TS',' · Joint')]
    for a,b in replacements:src=src.replace(a,b)
    need(src.count('JOINT PHASE SEARCH')==1 and ' · TS' not in src and ' · AO'not in src,
         'extended strategy caption')
    return src


def headline(rows,labels):
    def summarize(part):
        slope=[v['gain_fraction']for v in part]
        return dict(points=len(part),worst=min(slope),best=max(slope),median=st.median(slope),
                    larger=sum(v['gain']>EPS*max(v['baseline'],1.)for v in part),
                    transferred=sum(v['case']!=v['source']for v in part),
                    additional=sum(v['addition']>EPS*max(v['local'],1.)for v in part),
                    balanced=sum(v['balanced']for v in part))
    return {group+' '+m:summarize([z for z in rows if z['case'][0]==group and z['method']==m])
            for group in ('M','S')for m in labels if group!='S'or m!=STAT}


def products(folder=HERE,physical=True):
    cfgs=bank()
    sources=input_rows('pool',folder)
    old=sources['finite']
    new=load(folder)
    before=older(old,cfgs)
    marks=check_first(sources['first'],old)
    paths,selected=joint_stats(cfgs,sources,new)
    pairs=assess_arch(cfgs,old,new)
    updates=[]
    for a,b in zip(compare(old,cfgs),compare(new,cfgs),strict=True):
        need(all(a[k]==b[k]for k in ('low','high','method','cover')),'same budgets')
        if a['drop']or b['drop']:
            updates.append(dict(low=a['low'],high=a['high'],method=a['method'],cover=a['cover'],
                old_low=a['earlier'],old_high=a['later'],old_drop=a['drop'],
                new_low=b['earlier'],new_high=b['later'],new_drop=b['drop']))
    data=series({v:new[k]for k,v in cfgs.items()})
    summary=dict(initial=before,matched=len(marks),arch=len(pairs),
         old=decreases(list(compare(old,cfgs))),new=decreases(list(compare(new,cfgs))),
         first_screen=sum(v['candidates']for v in paths),repriced=sum(v['candidates']for v in selected),
         fixed_gap=max(v['set_gap']for v in selected),baselines=headline(selected,COHERENT),
         local_above_all=sum(v['gain_over_prices']>1.e-6 for v in paths),
         status=dict(Counter(v['reason']for v in paths)),total={
              k:sum(p[k]for p in paths)for k in ('trials','accepted','rejected','failures','unclosed')})
    if physical:
        print('Independent dense replay',check_tuples({'first':sources['first'],
                    'joint':sources['joint'],'pool':new},cfgs))
    files={'figure-%02d.svg'%i:chart(i,data)for i in range(2,13)}
    files.update({'curves.csv':table([dict(r,scheme=name(r['scheme']))for r in data]),
          'sweeps.csv':table(updates),'refinement.csv':table(paths),'candidates.csv':table(selected),
          'architecture.csv':table(pairs),'refresh.csv':table(marks),
          'audit.json':json.dumps(summary,indent=2,allow_nan=False)+'\n'})
    return files


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--new',type=Path)
    args.add_argument('--light',action='store_true')
    flags=args.parse_args()
    for k,v in products(flags.new or HERE,not flags.light).items():
        if flags.new:
            with (flags.new/k).open('xb')as stream:stream.write(v.encode('utf8'))
        else:need((HERE/k).read_text('utf8')==v,k)
    print('Compared all resource sweeps, command cohorts, final curves and architecture pairs.')

