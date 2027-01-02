"""One combined policy per setting and draw, including visibility boundaries.

Only candidates on the same channel realization are compared. Reprice
an incoming control at its actual operating point after each exchange.
"""
import sys
import argparse
import json
from collections import Counter
from pathlib import Path
BASE=Path(__file__).resolve().parent
ROUND=BASE.parent/'rounds'
EDGE=BASE.parent/'corners'
sys.path.insert(0,str(ROUND))
from exchange_loop import (
    HERE,ROOT,read,write,np,need,near,tab,layout,load,coordinates,
    ranks,key,folder,trials,recover,solve,verify_pair,evaluate,measures,
    rescore,diagnostics,pivots,passes,rays,KEYS,COLUMNS,NAMES,source,
    csv_text,support,LIMIT,BATCH,MATERIAL)
from summary_rounds import compare
from report_receive import plots

CAP=12


def corner():
    first=read(EDGE/'states.json')
    second=read(EDGE/'box.json')
    latest={key(t):t for t in first}
    need(len(latest)==63 and len(second)==14 and all(key(t)in latest for t in second),
         'visibility sources')
    latest.update({key(t):t for t in second})
    return list(latest.values())


def previous():
    z=read(ROUND/'assessment.json')
    need(z['pending']==0 or z['rounds']==CAP,'preceding loop')
    return ranks(z['rounds']+1,ROUND)


def replay(n,base=BASE):
    grid=previous()
    for j in range(1,n):
        for row in tab(folder(base,j)/'updates.csv'):
            i,q=key(row)
            old=grid[i][q-1]
            near(float(row['utility']),float(old['utility'])+float(row['change_utility']),1.e-8)
            need(float(row['change_utility'])>=-1.e-8,'retained value')
            grid[i][q-1]=row
    return grid


def more(j,base=BASE):
    prev=folder(base,j-1)
    bank=[('round',row)for row in trials(prev)]
    for a in tab(prev/'updates.csv'):
        if a['origin']!=a['id'] and not passes(a)['clear']:
            yield recover(a,bank)


def deferred(n,base=BASE):
    """A second comparison on nearly equal utilities, with normalized controls.

    Round one retains the original binary64 cutoff. Reconsider exclusively
    the local solutions it *did not* admit. An accepted near-tie requires
    improvement in the decimal evaluation, a strictly smaller same-side
    residual and a pass on both finite probes.
    """
    if n!=2:return [],[]
    sys.path.insert(0,str(EDGE))
    from inspect_angles import states
    from retune import accurate
    prior=folder(base,1)
    promoted=set(key(a)for a in tab(prior/'updates.csv'))
    options={key(a):a for a in trials(prior)if key(a)not in promoted}
    grid=replay(2,base)
    ready=[];records=[]
    for row,x,s,d,_ in states():
        label=key(row)
        if label not in options:continue
        i,k=label
        previous=grid[i][k-1]
        near(float(previous['utility']),d['utility'],1.e-10)
        q=options.pop(label)
        _,t=load(q)
        latest=diagnostics(x,t)
        gap=latest['utility']-d['utility']
        if abs(gap)>1.e-9 or x.archive:continue
        a=accurate(x,s)
        b=accurate(x,t)
        inc=float(b-a)
        near(float(a),d['utility'],1.e-8)
        near(float(b),latest['utility'],1.e-8)
        test=pivots(x,t,latest)[1]
        admit=bool(inc>0. and latest['side']<d['side'] and passes(dict(**latest,**test))['clear'])
        records.append(dict(id=i,seed=k,weight=float(x.rho),binary64=gap,
                            precise=inc,initial=d['side'],candidate=latest['side'],
                            max_probe=max(test.values()),accepted=int(admit)))
        if admit:ready.append(q)
    need(not options,'reviewed receiving states')
    return ready,records


def resolve(n,base=BASE):
    if n==1:return corner()
    return [solve(s)for s,_ in more(n,base)]+deferred(n,base)[0]


def accept(i,old,offers,tied=False):
    start=float(old['utility'])
    local=[j for j in offers if j[1]['id']==i]
    need(len(local)<=1,'one local solution')
    best=local[0]if local and (tied or local[0][0]>=start-2.e-12) else None
    foreign=max(offers,key=lambda o:o[0],default=None)
    if foreign and foreign[0]>max(start,best[0]if best else start)+LIMIT:return foreign
    return best


def assess(n,candidates,base=BASE):
    need(1<=n<=CAP and candidates,'nonempty inputs')
    work=Counter()
    extra,details=deferred(n,base)
    tied={key(v)for v in extra}
    if n==1:
        need(candidates==corner(),'verified local controls')
    else:
        stop=len(candidates)-len(extra)
        need(stop>=0 and candidates[stop:]==extra,'deferred trials')
        work['decimal_checks']=len(details)
        work['decimal_promotions']=len(extra)
        for j,((a,b),row)in enumerate(zip(more(n,base),candidates[:stop],strict=True)):
            report,_=verify_pair(j,a,row,b,True)
            for k in ('starts','steps','trials','cap','extra'):work[k]+=report[k]
            work['refined']+=int(report['change_utility']>LIMIT)
    bank=[measures(j,'round',r)for j,r in enumerate(candidates)]
    grid=replay(n,base)
    updates=[];contacts=[]
    for i,group in enumerate(grid):
        choices,tally=evaluate(i,group,bank)
        for row in tally:work.update(row)
        for seed,old in enumerate(group,1):
            result=accept(i,old,choices[seed],(i,seed)in tied)
            if result is None:continue
            score,z,scale=result
            x,state=rescore(i,z,scale,bank)
            d=diagnostics(x,state)
            _,probe=pivots(x,state,d)
            near(score,d['utility'],1.e-8)
            delta={'change_'+t:d[t]-float(old[t])for t in KEYS}
            home=i==z['id']
            need(delta['change_utility']>=(-1.e-8 if home else LIMIT-1.e-9),'admission')
            row=dict(id=i,seed=seed,label=z['label'],kind='round',origin=z['id'],scale=scale,
                     **{a:d[a]for a in COLUMNS},**probe,**delta)
            work['gain']+=int(delta['change_utility']>LIMIT)
            work['incoming']+=int(not home)
            work['pending']+=int(not home and not passes(row)['clear'])
            work['home_pending']+=int(home and not passes(row)['clear'])
            contacts.extend(rays(len(updates)+1,row,x,state[2]))
            updates.append(row)
            group[seed-1]=row
    remaining=sum(not passes(q)['clear']for group in grid for q in group)
    stats=dict(round=n,scheduled=len(candidates),selected=len(updates),remaining=remaining,
               next=work['pending'],work=dict(work),checks=support(grid))
    need(len(updates)>0,'positive set')
    result={'statistics.json':stats,'updates.csv':csv_text(updates),'contacts.csv':csv_text(contacts,NAMES)}
    if details:result['precision.csv']=csv_text(details)
    return result


def products(last,base=BASE):
    need(1<=last<=CAP,'pass count')
    prior=previous()
    grid=replay(last+1,base)
    initial=[source(i)for i in range(390)]
    used=set()
    history=[]
    for j in range(1,last+1):
        path=folder(base,j)
        u=read(path/'statistics.json')
        records=tab(path/'updates.csv')
        need(len(records)==u['selected'] and u['round']==j and len(trials(path))==u['scheduled'],
             'update accounting')
        need(j==1 or history[-1]['next']+u['work'].get('decimal_promotions',0)==u['scheduled'],'new solve count')
        history.append(u)
        used.update(map(key,records))
    need(history[-1]['next']==0 or last==CAP,'iteration budget')
    changes={(i,k)for i,g in enumerate(grid)for k,r in enumerate(g,1)if 'origin'in r}
    total,issues=compare(grid,initial,changes)
    incremental,check=compare(grid,prior,used)
    need(check==issues and len(issues)==history[-1]['remaining'],'remaining')
    def number(prefix,stats):
        return {k:sum(r[prefix+'_'+k]for r in stats)for k in ('ordinary','branch','probe','clear')}
    status=dict(rounds=last,steps=history,initial=number('previous',total),
                previous=number('previous',incremental),combined=number('final',total),
                versus_initial=sum(a['utility_up']for a in total),
                versus_previous=sum(a['utility_up']for a in incremental),
                distinct_changes=len(changes),new_changes=len(used),failed=len(issues),
                support=support(grid),max_change=max(a['utility_peak']for a in total))
    need(status['combined']['clear']+len(issues)==39000,'scope')
    files={'summary.csv':csv_text(total),'increment.csv':csv_text(incremental),
           'assessment.json':status}
    if issues:files['remaining.csv']=csv_text(issues)
    for name,content in plots(total).items():
        if name.endswith('.svg'):
            name=name.replace('received-','final-')
            content=content.replace('Final-setting optimization','Combined local search')
            content=content.replace('Local restarts and reuse','Visibility and box checks')
            content=content.replace('Maximum angle from the reference pose (degrees)',
                                    'Absolute limit per Euler angle (degrees)')
        files[name]=content
    return files


def record(files,base):
    for name,item in files.items():
        target=base/'charts'/name if name.endswith('.svg')else base/name
        target.parent.mkdir(exist_ok=True,parents=True)
        if name.endswith('.json'):write(target,item)
        else:
            with target.open('xb')as stream:stream.write(item.encode('utf8'))


def confirm(files,base):
    for name,item in files.items():
        target=base/'charts'/name if name.endswith('.svg')else base/name
        need((read(target)if name.endswith('.json')else target.read_text('utf8'))==item,name)


def fresh(base):
    for j in range(1,CAP+1):
        path=folder(base,j)
        path.mkdir(parents=True)
        proposals=resolve(j,base)
        for i in range(0,len(proposals),BATCH):
            write(path/f'trial-{i//BATCH:03d}.json',proposals[i:i+BATCH])
        result=assess(j,proposals,base)
        record(result,path)
        if not result['statistics.json']['next'] and (j!=1 or not deferred(j+1,base)[0]):break
    record(products(j,base),base)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solve',type=Path,help='new independent destination')
    parser.add_argument('--physical',action='store_true')
    args=parser.parse_args()
    if args.solve:fresh(args.solve)
    else:
        n=read(BASE/'assessment.json')['rounds']
        if args.physical:
            for j in range(1,n+1):
                path=folder(BASE,j)
                confirm(assess(j,trials(path)),path)
        confirm(products(n),BASE)
        print('Checked combined selections, local tests and all 706 chart values.')

