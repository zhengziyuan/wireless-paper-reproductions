"""Refine MIS candidates on the direct log-SINR of all echoes.

In the final evaluation every target can choose any offset. The incumbent
uses an actual phase pair, never a plotted SNR. Record its origin in the
independent power sweep alongside every new candidate and price transfer.
"""
from offset_search import (np,math,need,read,unpack,HERE,ROOT,Path,Counter,dump,
                  models,SENSE,layouts,RUNS,Echo,DB,precondition,improve,
                  stationarity,curvature,representatives,repeated_bound)

BANK=('cases-000-042','cases-000-048','cases-000-054','cases-015-000')


def originals(folder=ROOT/'power'):
    return {r['index']:r for name in BANK for r in read(folder/(name+'.json'))}


def coherent(z):
    v=np.r_[unpack(z['phi']),unpack(z['theta'])]
    need(len(v)==164 and max(abs(abs(v)-1.))<1.e-10,'phase pair')
    return np.angle(v)


class Fixed(Echo):
    def choose(self,x):
        F=self.fields(*self.angles(x))
        return self.payout(F)[self.target,self.plan],self.plan


def score(v,x):
    return float(np.min(v.choose(x)[0])*DB)


def adjust(v,x,stress=False):
    before=score(v,x)
    a=stationarity(v,x)
    steps=calls=restored=0
    tag='retained'
    if not a['passed']:
        x,l=improve(v,x,cap=145 if stress else 78,tol=1.8e-6)
        steps+=l['steps']
        calls+=l['calls']
        tag=l['return_reason']
        a=stationarity(v,x)
    second=0
    if not a['passed']:
        d=curvature(v,x,cap=80 if stress else 36)
        second=d['steps']
        calls+=d['calls']
        restored=d['restored']
        x=np.array(d['x'])
        a=d['certificate']
        tag=d['reason']
    need(score(v,x)>=before-1.e-8,'monotone solve')
    return x,dict(tangent=steps,curved=second,calls=calls,repairs=restored,
          reason=tag,gradient=a['gradient'],slack=a['slack'],passed=a['passed'])


def polish(v,x,order=None):
    before=score(v,x)
    work=v
    if order is not None:
        work=Fixed(v.scene,1.)
        work.eta=v.eta
        work.plan=np.asarray(order)
    z,trace=precondition(work,x,stages=(.12,.025,.004,.0006,.00007),cap=68)
    if score(v,z)<before:z=x
    index=score(v,z)
    y,cost=adjust(v,z)
    return y,dict(before=before,after_smoothing=index,final=score(v,y),
                  fixed=order is not None,steps=sum(r['steps']for r in trace),
                  smoothing_calls=sum(r['calls']for r in trace),
                  smooth_exits=[r['status']for r in trace],**cost)


def select(v,x,records,main):
    scores=np.array([score(v,y)for y in x])
    q=int(np.argmax(scores))
    y,log=adjust(v,x[q],stress=True)
    r=v.metrics(y)
    need(r['worst']>=max(scores)-1.e-8 and (main is None or r['worst']>=main-1.e-8),'complete selection')
    test=stationarity(v,y)
    need(test['schedule']==r['schedule'],'same returned route')
    return dict(old=main,pick=q,attempts=records,final_check=log,
                x=y.tolist(),metrics=r,price=test)


def start_set(group,seed,config=SENSE,power=ROOT/'power'):
    available=originals(power) if power is not None else None
    cluster=layouts(config)[group]
    vlist=models(group,config)
    canonical,counts=representatives(cluster[0][3])
    need(seed['routes']==counts and seed['group']==group,'unique schedules')
    data={}
    for t in seed['rows']:
        j,name=t['point'],t['name']
        model=vlist[j,name]
        index=next(r[2]for r in cluster if r[1]==j)
        if available is None:
            variants=[]
            record=[]
            initial=None
        else:
            raw=available[index]
            label=next(s for s,value in RUNS.items()if value==name)
            prev=raw['designs'][label]
            need(abs(t['level']-model.eta)<1.e-15 and raw['scene']==model.scene,
                 'upstream power')
            x=coherent(prev)
            initial=score(model,x)
            need(abs(initial-prev['solution']['worst'])<1.e-7,'upstream incumbent')
            variants=[x]
            record=[dict(source='previous',final=initial)]
        for i,s in enumerate(t['winners']):
            z=np.array(s['x'])
            r=canonical[s['representative']]
            need(np.array_equal(r,s['path']) and len(z)==model.size,
                 'prescribed branch')
            need(abs(score(model,z)/DB-s['flexible'])<1.e-7 and
                 abs(model.metrics(z,r)['worst']/DB-s['fixed'])<1.e-7,'incoming levels')
            modes=[r]
            if s['flexible']>s['fixed']+1.e-8:modes.append(None)
            for order in modes:
                y,log=polish(model,z,order)
                variants.append(y)
                record.append(dict(source='shortlist',rank=i,representative=s['representative'],**log))
        chosen=select(model,variants,record,initial)
        data[j,name]=dict(point=j,index=index,name=name,**chosen)
    need(list(data)==list(vlist),'ordered configurations')
    return data


def transfer(group,first,config=SENSE):
    vlist=models(group,config)
    chosen=first.copy()
    for key,v in vlist.items():
        recipient=first[key]
        own=np.array(recipient['x'])
        x=[own]
        log=[dict(source='first',final=score(v,own))]
        # Every other first-stage design from this direction set is
        # legal. Refit against the receiving power before comparing.
        for src,donor in first.items():
            if src==key:continue
            z=np.array(donor['x'])
            y,cost=polish(v,z)
            x.append(y)
            log.append(dict(source='transfer',origin=list(src),**cost))
        record=select(v,x,log,recipient['old'])
        delta=record['metrics']['worst']-recipient['metrics']['worst']
        need(delta>=-1.e-8,'retention')
        chosen[key]=dict(point=key[0],index=recipient['index'],name=key[1],**record)
    return chosen


def solve(group,folder=HERE/'seeds',config=SENSE,power=ROOT/'power'):
    seed=read(folder/('seed-%d.json'%group))
    init=start_set(group,seed,config,power)
    finish=transfer(group,init,config)
    vlist=models(group,config)
    results=[]
    for key,v in vlist.items():
        row=finish[key]
        p=row['price']
        own=row['metrics']['worst']
        cap=repeated_bound(v)
        need(cap is None or own>cap+1.e-8,'same-slot exclusion')
        other=max((score(v,np.array(z['x'])),y) for y,z in finish.items())
        results.append(dict(point=row['point'],index=row['index'],name=row['name'],
                      level=v.eta,repeated=cap,first=init[key],chosen=row,
                      later_gain=other[0]-own,offered=list(other[1])))
    return dict(group=group,results=results)


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--seeds',type=Path,default=HERE/'seeds')
    cli.add_argument('--power',type=Path,default=ROOT/'power')
    cli.add_argument('--out',type=Path,required=True)
    args=cli.parse_args()
    args.out.mkdir(parents=True)
    for k in range(7):
        z=solve(k,args.seeds,power=args.power)
        dump(args.out/('group-%d.json'%k),z)
        print(k,[r['chosen']['metrics']['worst'] for r in z['results']])
