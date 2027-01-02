"""Assess the cost of screening based on the short optimization trajectory."""
import csv
import io
import numpy as np
from refine_all import (KEYS,LAWS,DB,BATCH,HERE,SENSE,FOLDER,packets,Echo,read,need)
from chartformat import Canvas,axis,ticks,line,key,INK,MUTED,GREEN,ORANGE,BLUE


def check_group(model,g,base,cache):
    a,b=g['first'],g['stop']
    need((a,b)==(base['first'],base['stop'])and g['replay_error']<1.e-8,'fixed run')
    n=b-a
    rows=np.array(g['rows'])
    w=np.asarray(g['weights'])
    slots=np.asarray(g['slots'])
    need(rows.shape==(n,len(KEYS))and np.isfinite(rows).all(),'complete table')
    need(np.array_equal(rows[:,0],np.arange(a,b))and np.min(rows[:,2]-rows[:,1])>=-1.e-9,
         'paired objectives')
    need(np.max(abs(rows[:,1]-np.array(base['raw'])[:,3]))<1.e-8,'same short budget')
    need(np.array_equal(rows[:,3],rows[:,0]==base['winner']),'screening case')
    need(cache['seed']==base['winner'] and
         abs(rows[base['winner']-a,2]-cache.get('refined',cache)['terminal'])<1.e-8,
         'reused solve')
    need(w.shape==slots.shape==(n,model.k) and np.max(abs(w.sum(1)-1.))<1.e-8 and w.min()>=-1.e-11,
         'simplex multipliers')
    need(slots.min()>=0 and slots.max()<model.offsets and np.array_equal(slots,slots.astype(int)),
         'feasible choices')
    need(np.all(rows[:,3:]>=0) and np.max(rows[:,4])<=900 and np.max(rows[:,8])<=80,
         'iteration budgets')
    passed=(rows[:,10]<=1.e-5)&(rows[:,11]<=1.e-6)
    need(np.array_equal(rows[:,-1],passed),'stopping tests')
    best=int(np.argmax(rows[:,2]))
    need(best+a==g['winner'],'block winner')
    examples={t['trial']-a:np.array(t['x'])for t in g['example']}
    need(set(examples)=={best,*np.flatnonzero(~passed)},'witness coverage')
    err=0.
    for j,x in examples.items():
        need(x.shape==(656,),'both surfaces')
        ph,th=model.angles(x)
        direct=model.payout(model.response(ph,th)).max(1)
        value,J=model.gradient(x,slots[j].astype(int))
        norm=np.linalg.norm(w[j]@J)
        slack=w[j]@(value-value.min())
        err=max(err,float(max(abs(value-direct))),abs(value.min()-rows[j,2]),
                 abs(norm-rows[j,10]),abs(slack-rows[j,11]))
    need(err<1.e-7,'power, assignment and gradient')
    return rows,float(err),examples[best]


def combine(root=HERE,inputs=SENSE,folder=FOLDER,blocks=188):
    scene=read(inputs/'settings.json')['points'][0]
    raw,cache=packets(root)
    records={k:[]for k in LAWS}
    winners={};counts=0
    err=0.
    for j in range(blocks):
        g=read(folder/'results'/f'block-{j:03d}.json')
        for tag,q in zip(LAWS,g,strict=True):
            need(q['first']==j*BATCH and q['law']==tag,'order')
            r,e,z=check_group(Echo(scene,LAWS[tag]),q,raw[j,tag],cache[j,tag])
            counts+=len(q['example'])
            err=max(err,e)
            records[tag].append(r)
            idx=np.argmax(r[:,2])
            if tag not in winners or r[idx,2]>winners[tag]['score']:
                winners[tag]=dict(trial=q['winner'],score=float(r[idx,2]),x=z.tolist(),
                      slots=q['slots'][idx],weights=q['weights'][idx])
    return {k:np.vstack(t)for k,t in records.items()},winners,counts,err


def stats(r):
    before=r[:,1]*DB
    after=r[:,2]*DB
    reps=np.flatnonzero(r[:,3])
    top=int(after.argmax())
    old=int(before.argmax())
    i=int(reps[after[reps].argmax()])
    idx=np.arange(len(r))//32
    changed=sum(int(before[idx==h].argmax()!=after[idx==h].argmax())for h in range(len(reps)))
    def show(j):
        return dict(start=j,prior=float(before[j]),later=float(after[j]),gap=float(after[top]-after[j]),
                    prior_rank=int(1+np.sum(before>before[j]+1.e-8)))
    delta=after-before
    return dict(tests=len(r),blocks=len(reps),changed=changed,best_early=show(old),
           block_screen=show(i),all=show(top),before=float(np.mean(before)),
           after=float(np.mean(after)),gain=float(np.mean(delta)),
           se=float(np.std(delta,ddof=1)/np.sqrt(len(r))),higher=int(np.sum(delta>1.e-6)),
           monotone=float(delta.min()),max_gain=float(delta.max()),
           first=int(sum(r[:,7])),passed=int(sum(r[:,-1])),
           derivative=float(r[:,10].max()),complementarity=float(r[:,11].max()),
           changed_metric=int((r[:,6]>0).sum()),calls=int(np.sum(r[:,5]+r[:,9])),
           steps=int(np.sum(r[:,4])),curved_steps=int(np.sum(r[:,8])))


def plot(data):
    c=Canvas(1188,919,'3  /  5  /  6     |     Does a short screening run choose the final winner?',
      'The same 6,000 initial phases at both noise scales. Each design receives its own continuation, including the early leaders.')
    key(c,82,110,'30 outer sweeps',INK,'7 5',False)
    key(c,351,110,'After continuation',GREEN,dot=False)
    key(c,679,110,'Mean gain within a percentile bin',ORANGE,dot=False)
    rows=[]
    for j,tag in enumerate(LAWS):
        title=['Single PRI','Recovered scale'][j]
        q=data[tag]
        u=q[:,1]*DB;v=q[:,2]*DB
        step=np.arange(101)
        xt=step[::20]
        x=80+589*j
        a,b=np.percentile(u,step),np.percentile(v,step)
        r=axis(c,x,187,462,211,title+'    /    Minimum SINR (dB)',
             xt,ticks(np.r_[a,b],start=float(min(a))), 'Percentile among all returns')
        line(c,r,step,b,GREEN,2.4)
        line(c,r,step,a,INK,2.,False)
        order=np.argsort(u,kind='stable')
        gain=(v-u)[order].reshape(100,60).mean(1)
        r=axis(c,x,535,462,211,title+'    /    Change after screening (dB)',
             xt,ticks(gain),'Percentile of the short-run score')
        line(c,r,step[:-1]+.5,gain,ORANGE)
        for i in step:
            rows.append(dict(law=tag,percentile=int(i),short=a[i],continued=b[i],
                  mid_percentile=i+.5 if i<100 else None,mean_gain=gain[i]if i<100 else None))
    c.label(33,856,'The top panels sort each set of scores separately. Each point below averages 60 paired changes after sorting by the short-run score.',14,MUTED)
    c.label(33,883,'A continuation tests first-order conditions on a selected schedule. The ranking compares feasible designs, without a global guarantee.',14,MUTED)
    out=io.StringIO()
    t=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    t.writeheader();t.writerows(rows)
    return c.finish(),out.getvalue()


def native(folder,d):
    ranges=sorted((folder.glob('native-*.json')))
    tested=0;errors=[];count=[]
    for f in ranges:
        t=read(f)
        a,b=t['first'],t['stop']
        need(a==tested and t['trials']==t['designs']==2*(b-a),'interval')
        need(t['passed']==[int(sum(d[k][a:b,-1]))for k in LAWS],'MATLAB statuses')
        errors.append(t['max_errors']);count.append(t['designs']);tested=b
    need(tested==6000 and len(errors)>0 and np.max(errors)<1.e-7,'every terminal design')
    return dict(designs=sum(count),errors=np.max(errors,axis=0).tolist())


def build(root=HERE,inputs=SENSE,folder=FOLDER):
    data,winners,count,err=combine(root,inputs,folder)
    results={k:stats(d)for k,d in data.items()}
    results.update(examples=count,worst_error=err,native=native(folder,data))
    svg,table=plot(data)
    return dict(winners=winners,summary=results,svg=svg,csv=table)


if __name__=='__main__':
    from compare import same,tabular
    results=build()
    for k in ['winners','summary']:same(results[k],read(FOLDER/(k+'.json')),k)
    tabular(results['csv'],FOLDER/'distribution.csv')
    need(results['svg']==(FOLDER/'distribution.svg').read_text('utf8'),'distribution chart')
    print('Verified all paired outcomes and',results['summary']['examples'],'independent physical witnesses.')
