"""Service and duty factors for a separate statistical scheduling extension."""
import csv
import io
from group_service import (P,TAU,HERE,model,need,admission,Slot,estimate,unpack,links,
                           random,covariances,adj,squared,np,json,statistics)
from plots import Canvas,axis,curve,GREEN,BLUE,GOLD,GREY,MUTED,INK

METHODS=('direct','alignment','optim')


def read(f):return json.loads((HERE/f).read_bytes())


def diff(a,b):
    x,y=np.asarray(a),np.asarray(b)
    need(x.shape==y.shape,'matching arrays')
    return float(abs(x-y).max())


def inspect(scene,plan,q,sample):
    k=16-q['U']
    n=q['groups'];u=q['U']
    need((plan['U'],plan['db'])==(u,q['db'])and scene['U']==u and n==len(plan['parts']),'setting')
    need(n*u==q['slots'] and q['draws']==1000 and diff(q['duty'],[1./n]*k)<1.e-12,'time fraction')
    need(sorted(i for y in plan['parts']for i in y['users'])==list(range(k)),'coverage')
    error=0.;mc={};rows=[]
    for m in METHODS:
        z=q['methods'][m]
        x=model(scene,plan['db'],1.,0. if m=='direct'else .04)
        block=links(x,sample)
        totals=np.zeros((1000,16))
        power=[];score=[];gaps=[]
        cnt=0;passed=0;chosen=0
        rates=np.zeros(k)
        need(len(z['points'])==q['slots'],'slot count')
        for j,r in enumerate(z['points']):
            need((r['group'],r['user'])==divmod(j,u) and r['method']==m,'schedule')
            e=Slot(x,plan['parts'][j//u],k+j%u)
            W=unpack(r['beam'])
            p=np.exp(1j*np.array(r['angles']))
            if m=='alignment':need(diff(p,np.exp(1j*e.alignment()))<1.e-10,'alignment phase')
            C=covariances(x,p)[0][e.users]
            H=np.sum(W.conj()*(C@W),axis=1).real
            s=H.diagonal().copy();np.fill_diagonal(H,0.)
            a=s/(1.+H.sum(axis=1))
            power.append(float(squared(W).sum()))
            d=r['certificate'];v=np.array(d['price'])
            B=np.eye(16)+np.einsum('i,ijk->jk',v,C)
            dual=B-(v*(1.+1./a))[:,None,None]*C
            mineig=float(np.linalg.eigvalsh(.5*(dual+adj(dual))).min())
            gaps.append(mineig)
            need(min(v)>0. and mineig>-1.e-7,'dual eigenvalues')
            error=max(error,diff(a,r['ratios']),diff(squared(W).sum(axis=0),d['power']),
                   abs(sum(v)-P),abs(power[-1]-P),max(abs(a[:-1]-TAU)),abs(mineig-d['minimum']))
            obj,g=e.derivative(W,p)
            error=max(error,abs(obj-r['rate']),abs(obj-np.log2(1.+a[-1])))
            score.append(obj)
            if m=='optim':
                tr=r['history']['runs']
                win=r['history']['chosen']
                need([b['seed']for b in tr]==list(range(8)) and
                     tr[win]['value']==max(b['value']for b in tr),'best of eight')
                cnt+=len(tr)
                passed+=sum(b['stopped']for b in tr)
                chosen+=int(tr[win]['stopped'])
                error=max(error,abs(tr[win]['gradient']-np.linalg.norm(g)),abs(obj-tr[win]['value']))
            t=estimate(e,block,p,W)
            avg=np.log2(1.+t)
            out=(t[:,:-1]<TAU).mean(axis=0)
            rates[e.users[:-1]]+=out/u
            totals[:,e.users]+=avg/q['slots']
            error=max(error,diff(out,r['outage']),diff(avg.mean(axis=0),r['mc']))
        mc[m]=totals[:,k:].sum(axis=1)
        avg,se=statistics(mc[m])
        error=max(error,abs(avg-z['mean']),abs(se-z['SE']),diff(totals.mean(axis=0),z['per_user']),
            diff(rates,z['protected_outage']),abs(z['min_service']-totals[:,:k].mean(axis=0).min()),
            abs(z['min_hotspot']-totals[:,k:].mean(axis=0).min()),abs(z['moment']-np.mean(score)))
        rows.append(dict(U=u,db=q['db'],groups=n,protected_duty=1./n,hotspot_duty=1./u,
            method=m,moment=z['moment'],mean=z['mean'],SE=z['SE'],weakest_hotspot=z['min_hotspot'],
            weakest_protected=z['min_service'],max_outage=max(z['protected_outage']),
            starts=cnt,stopped=passed,states=q['slots'],stationary=chosen if m=='optim'else None))
    for p in q['pairs']:
        d=mc[p['first']]-mc[p['second']]
        avg,se=statistics(d)
        error=max(error,abs(avg-p['mean']),abs(se-p['SE']))
    need(error<1.e-7,'slot-level controls')
    return rows,error


def output():
    s=read('scenes.json')
    plans=read('group-admission.json')
    need(len(plans)==18,'plans')
    slopes=read('group-slopes.json')
    need(len(slopes)==sum(len(p['parts'])for p in plans)and max(t['angle_error']for t in slopes)<1.e-5,'gradients')
    errors=[];table=[];pairs=[]
    sample=random()
    for j,p in enumerate(plans):
        t=read(f'slots/case-{j:02d}.json')
        q,err=inspect(s[t['U']-1],p,t,sample)
        table.extend(q);errors.append(err)
        pairs.extend([dict(U=t['U'],db=t['db'],**item)for item in t['pairs']])
    cols=[]
    for block in [table,pairs]:
        b=io.StringIO()
        w=csv.DictWriter(b,list(block[0]),lineterminator='\n')
        w.writeheader();w.writerows(block)
        cols.append(b.getvalue())
    designs=[t for t in table if t['method']=='optim']
    z={k:sum(v[k]for v in designs)for k in ['starts','stopped','states','stationary']}
    z.update(groups=[t['groups']for t in designs],
            rate_range=[f(r['mean']for r in designs)for f in (min,max)],
            min_protected=min(r['weakest_protected']for r in designs),
            min_hotspot=min(r['weakest_hotspot']for r in designs),
            largest_outage=max(r['max_outage']for r in designs))
    for k in ('direct','alignment'):
        d=[r for r in pairs if r['first']=='optim'and r['second']==k]
        z[k]=dict(paired_gains=sum(r['mean']>0. for r in d),positive=sum(r['mean']-1.96*r['SE']>0 for r in d),
                  gain_range=[f(r['mean']for r in d)for f in (min,max)])
    return dict(summary=z,results=cols[0],differences=cols[1],error=max(errors),svg=draw(table))


def draw(rows):
    c=Canvas(1152,864,'Serving protected users in groups',
       'Statistical CSI    /    3 dB active protection    /    Ground Rician factor 0 dB    /    Frame means over 1,000 channel draws')
    for i,(name,col)in enumerate([('No RIS',BLUE),('Phase alignment',GOLD),('Optimized phase',GREEN)]):
        x=38+i*285
        c.line(x,110,x+30,110,col,2.6)
        c.dot(x+15,110,col,3.5)
        c.label(x+40,115,name,14,col,bold=True)
    c.label(36,164,'Mean sum rate for the hotspot    /    bit/s/Hz',16,INK,bold=True)
    c.label(36,483,'Mean rate for the least served protected user    /    bit/s/Hz',16,INK,bold=True)
    for j,db in enumerate((0,10,20)):
        a=[r for r in rows if r['db']==db]
        x=77+368*j
        for i,key in enumerate(['mean','weakest_protected']):
            peak=max(v[key]for v in rows)
            inc=2 if not i else .25
            y=[inc*r for r in range(int(np.ceil(peak/inc))+1)]
            xy=axis(c,x,222+i*325,300,163,f'Satellite factor {db} dB',range(1,7),y,'Hotspot users',(.75,6.25))
            for m,col in zip(METHODS,[BLUE,GOLD,GREEN]):
                series=[(r['U'],r[key])for r in a if r['method']==m]
                curve(c,xy,series,col)
        for r in a:
            if r['method']=='optim':c.label(xy[0](r['U']),794,r['groups'],13,MUTED,'middle',True)
    c.label(36,794,'G',14,INK,bold=True)
    c.label(36,826,'G is the group count. Each protected user is served for 1/G of the frame. Each hotspot gets 1/U.',14)
    c.label(36,849,'All averages include idle time. The threshold applies to the active-slot ratio of mean powers.',14,MUTED)
    return c.finish()


if __name__=='__main__':
    q=output()
    need(q['summary']==read('group-summary.json'),'summary')
    for k in ('results','differences'):
        need(q[k]==(HERE/f'group-{k}.csv').read_text('utf-8'),k)
    need(q['svg']==(HERE/'groups.svg').read_text('utf-8'),'figure')
    print(q['summary'],q['error'])
