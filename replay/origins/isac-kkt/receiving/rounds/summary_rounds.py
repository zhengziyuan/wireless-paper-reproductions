"""Aggregate locked promotions, with paired uncertainties and unresolved cases."""
import argparse
import math
from collections import Counter
from exchange_loop import (BASE,HERE,ROOT,MAX_ROUNDS,MATERIAL,shortlist,folder,ranks,read,
                           need,near,source,passes,DIST,tab,layout,support,key,exchange,csv_text)
from report_receive import aggregate,plots,residue


def audit_step(k,root=BASE):
    folder0=folder(root,k)
    meta=read(folder0/'statistics.json')
    rows=tab(folder0/'updates.csv')
    jobs=shortlist(k,root)
    raw=tab(folder0/'probes.csv')
    native=read(folder0/'native.json')
    need(meta['round']==k and len(rows)==meta['selected']==native['cases']
         and meta['scheduled']==len(jobs)==len(raw)and native['index']==k,'round labels')
    need([key(x)for x in raw]==[key(x)for x in jobs],'selected draw ids')
    need([key(y)for y in rows]==sorted(set(key(y)for y in rows)),'unique promotions')
    count=sum(a['id']!=a['origin']for a in rows)
    need(count==native['incoming']==meta['work']['foreign']and
         len(shortlist(k+1,root))==meta['next'],'transferred states')
    return dict(round=k,local=len(raw),accepted=len(rows),transfers=count,
                material=sum(float(a['change_utility'])>MATERIAL for a in rows),
                starts=sum(int(a['starts'])for a in raw),steps=sum(int(a['steps'])for a in raw),
                offers=meta['work']['eligible'],admitted=meta['work']['admitted'],
                need_work=meta['next'],unresolved=meta['remaining'])


def compare(grid,pristine,changed):
    ps=layout()[0][:390]
    stats=[];problems=[]
    for i,p in enumerate(ps):
        current=grid[i];old=pristine[i]
        origins=[int(q['origin'])if 'origin'in q else int(q['source'])for q in current]
        actual=0;used=0;moved=0
        for j,(a,b)in enumerate(zip(old,current,strict=True),1):
            need(key(a)==key(b)==(i,j),'same channel')
            gain=float(b['utility'])-float(a['utility'])
            near(float(b['utility']),float(b['rate'])-p.rho*float(b['nmse']),1.e-9)
            need(gain>=-1.e-8 and 0.<=float(b['nmse'])<=1.+1.e-9 and
                 float(b['overlap'])>1.e-14,'usable result')
            actual+=int(gain>MATERIAL)
            if (i,j)in changed:
                used+=1
                moved+=int(origins[j-1]!=i)
            if not passes(b)['clear']:
                normal,side,probe=residue(b)
                problems.append(dict(id=i,seed=j,origin=origins[j-1],rho=p.rho,exponent=p.b,
                    ordinary=normal,branch_residual=side,best_probe=probe,overlap=float(b['overlap']),
                    min_abs_cosine=float(b['cosine']),utility=float(b['utility'])))
        counts=dict(used=used,improved=actual,moved=moved)
        stats.append(aggregate(i,p,ps,old,current,origins,counts))
    return stats,problems


def products(last,root=BASE):
    need(1<=last<=MAX_ROUNDS,'iteration count')
    rows=[audit_step(k,root)for k in range(1,last+1)]
    need(rows[-1]['need_work']==0 or last==MAX_ROUNDS,'complete budget')
    base=ranks(1,root)
    grid=ranks(last+1,root)
    changed={key(a) for k in range(1,last+1)for a in tab(folder(root,k)/'updates.csv')}
    main=[source(i)for i in range(390)]
    new=changed|{(i,j) for i,group in enumerate(base)for j,q in enumerate(group,1) if 'origin'in q}
    stats,remaining=compare(grid,base,changed)
    total,again=compare(grid,main,new)
    need(remaining==again and len(remaining)==rows[-1]['unresolved'],'resolution accounting')
    for i,v in enumerate(tab(HERE/'summary.csv')):
        need(int(v['id'])==i,'source ids')
        for k in ('utility','rate','nmse','ordinary','branch','probe','clear'):
            near(float(v['final_'+k]),stats[i]['previous_'+k],1.e-8)
    summary=dict()
    for name,tag,data in [('main','previous',total),('exchange','previous',stats),('final','final',stats)]:
        summary[name]={k:sum(v[tag+'_'+k]for v in data)for k in ('ordinary','branch','probe','clear')}
    summary.update(rounds=last,changed_draws=len(changed),unresolved=len(remaining),
                   rechecked=sum(v['local']for v in rows),
                   receiver_gain=sum(v['utility_up']for v in stats),gain_from_main=sum(v['utility_up']for v in total),
                   pending=rows[-1]['need_work'],support=support(grid))
    need(summary['final']['clear']+len(remaining)==39000,'whole bank')
    result={'rounds.csv':csv_text(rows),'summary.csv':csv_text(stats),'main.csv':csv_text(total),
            'assessment.json':summary}
    if remaining:
        result['remaining.csv']=csv_text(remaining)
    for name,body in plots(stats).items():
        if name.endswith('.svg'):
            name=name.replace('received-','rounds-')
            body=body.replace('Final-setting optimization','Repeated local solves')
            body=body.replace('Local restarts and reuse','Reoptimized transfers')
        result[name]=body
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--physical',action='store_true')
    args=parser.parse_args()
    n=read(BASE/'assessment.json')['rounds']
    if args.physical:
        for k in range(1,n+1):
            for name,item in exchange(k).items():
                f=folder(BASE,k)/name
                need((read(f)if name.endswith('.json')else f.read_text(encoding='utf8'))==item,name)
    for name,item in products(n).items():
        path=BASE/'charts'/name if name.endswith('.svg')else BASE/name
        need((read(path) if name.endswith('.json')else path.read_text(encoding='utf8'))==item,name)
    print('Verified',n,'rounds on 390 settings with 100 matched channels each.')
