"""Compare simultaneous beams and explicit hotspot time allocations."""
import argparse
import csv
import io
import json
from pathlib import Path
import numpy as np
from balanced import (K,U,P,HIGH,TOL,LABELS,HERE,ALL,SLOTS,scenario,need,config,fields,
                      evaluate,objective,solve,derivatives,adj)
from channel import combine,link
from plots import Canvas,INK,MUTED,GREEN,ORANGE,BLUE,GREY

NAMES=('Sum, direct','Sum, alternating',
       'Together, direct','Together, sum phases','Together, optimized',
       'Slots, direct','Slots, sum phases','Slots, shared phase','Slots, switch phases')


def read(f):
    return json.loads(Path(f).read_bytes())


def unpack(v):
    return np.array(v['real'])+1j*np.array(v['imag'])


def csv_string(rows):
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def table(folder):
    winners={}
    report=[]
    for j,name in enumerate(LABELS):
        entries=read(folder/f'starts-{j}.json')
        need([v['seed']for v in entries]==list(range(50))and all(v['tag']==name for v in entries),
             'complete set of starts')
        winners[name]=best=max(entries,key=lambda t:t['value'])
        z,p=scenario()
        # The common counterfactual channels are not accessed here.
        for v in entries:
            y,g,_,_=evaluate(z,p,np.array(v['angles']),objective(name))
            gap=np.linalg.norm(g)
            need(abs(y-v['value'])<1.e-8 and abs(gap-v['gradient'])<1.e-7 and
                 v['passed']==(v['gradient']<=TOL) and v['value']>=v['first']-1.e-10,'returned state')
        report.append(dict(objective=name,chosen=best['seed'],passed=sum(v['passed']for v in entries),
            selected_pass=best['passed'],lowest=min(v['value']for v in entries),
            median=float(np.median([v['value']for v in entries])),best=best['value'],
            worst_gradient=max(v['gradient']for v in entries),selected_gradient=best['gradient'],
            steps=sum(v['steps']for v in entries),calls=sum(v['calls']for v in entries),
            inner=sum(v['inner']for v in entries)))
    return winners,report


def schedules(folder,origin):
    best,report=table(folder)
    base=read(origin)
    need(base['U']==6 and base['db']==20 and abs(base['target']-HIGH)<1.e-10,'sum-rate reference')
    designs=base['designs']
    out=[]
    def group(slots,use_ris,weights):
        out.append(dict(name=NAMES[len(out)],surface=int(use_ris),slots=slots,time=list(weights)))
    for key in ['NoRIS','AO']:
        q=designs[key]
        a=np.angle(unpack(q['phase']))
        group([dict(ids=list(ALL),phase=a.tolist(),**q['W'])],key=='AO',[1.])
    phase=np.angle(unpack(designs['AO']['phase']))
    def create(use_ris,a,g):
        z,p=scenario(use_ris)
        return evaluate(z,p,np.array(a),g,True)[-1]
    def duties(records):
        inv=1./np.log2(1.+np.array([w['common'] for w in records]))
        return (inv/inv.sum()).tolist()
    for name,g in (('simultaneous',(ALL,)),('shared',SLOTS)):
        for active,angles in [(False,np.zeros(25)),(True,phase),(True,best[name]['angles'])]:
            r=create(active,angles,g)
            group(r,active,duties(r))
    r=[create(True,best[k]['angles'],objective(k))[0]for k in LABELS[2:]]
    group(r,True,duties(r))
    return out,report


def check_certificate(C,v,indices):
    y=np.array(v['proof']['prices'])
    upper=v['proof']['upper']
    goals=np.r_[np.full(K,HIGH),np.full(len(indices)-K,upper)]
    C=C[indices]
    S=np.eye(16)+np.einsum('i,ijk->jk',y,C)
    slack=S-((1.+1./goals)*y)[:,None,None]*C
    low=np.linalg.eigvalsh((slack+adj(slack))*.5).min()
    need(low>0 and y.min()>0 and y.sum()>P and 0.<upper-v['common']<1.e-4*max(v['common'],1.),
         'fixed-phase upper bound')
    return float(upper-v['common'])


def verify(plans):
    need(len(plans)==9,'schedule count')
    draws=link(config(20,U),0,1000)
    H,G,B,_=draws
    rows=[];details=[];samples=[]
    for i,design in enumerate(plans):
        key=design['name']
        use=bool(design['surface'])
        need(key==NAMES[i] and use==(i not in (0,2,5)), 'policy order')
        z,_=scenario(use)
        q=design['slots']
        lengths=np.array(design['time'])
        need(len(q)==(1 if i<5 else 6) and min(lengths)>0. and abs(lengths.sum()-1.)<1.e-12,
             'hotspot schedule')
        efficiency=np.zeros(16)
        time=np.zeros(16)
        frame=np.zeros((1000,16))
        failures=np.zeros(K)
        protected=1.e6;gap=0.
        for j,(y,t) in enumerate(zip(q,lengths,strict=True)):
            ids=np.array(y['ids'],int)
            need(np.array_equal(ids,list(ALL)if len(q)==1 else [j]),'served directions')
            if i!=8:need(y['phase']==q[0]['phase'],'constant phases')
            phi=np.array(y['phase'])
            w=unpack(y)
            active=np.r_[np.arange(K),K+ids]
            a=np.sum(abs(w)**2,axis=0)
            need(abs(a.sum()-100)<1.e-8 and np.all(np.delete(a,active)==0.),'active streams')
            C=fields(z,np.exp(1j*phi))
            p=np.einsum('ij,aij->aj',w.conj(),C@w).real
            sig=p.diagonal().copy()
            np.fill_diagonal(p,0.)
            sinr=sig/(1.+p.sum(axis=1))
            protected=min(protected,min(sinr[:K]))
            need(min(sinr[:K])>=HIGH-1.e-8,'protected in each slot')
            if i>=2:
                need(min(a[active])>0 and max(abs(sinr[K+ids]-y['common']))<1.e-8,'balanced beams')
                gap=max(gap,check_certificate(C,y,active))
            efficiency+=t*np.log2(1.+sinr)
            time[active]+=t
            R=combine(H,G,B,np.broadcast_to(phi,(len(H),25))) if use else H
            gain=abs(R@w)**2
            signal=np.diagonal(gain,axis1=1,axis2=2).copy()
            index=np.arange(16)
            gain[:,index,index]=0.
            sn=signal/(1.+gain.sum(axis=2))
            frame+=t*np.log2(1.+sn)
            failures+=t*(sn[:,:K]<HIGH).mean(axis=0)
        need(max(abs(time[:K]-1.))<1.e-12,'all protected users on')
        if i>=2:need(np.ptp(efficiency[K:])<1.e-8,'equal first objective')
        avg=frame.mean(axis=0)
        least=frame[:,K:].min(axis=1)
        total=frame[:,K:].sum(axis=1)
        samples.append(total)
        rows.append(dict(policy=key,slots=len(q),normalized_target=float(protected),
              stat_min=float(min(efficiency[K:])),stat_sum=float(sum(efficiency[K:])),
              worst_average=float(min(avg[K:])),average_min=float(least.mean()),mean=float(total.mean()),
              se=float(total.std(ddof=1)/np.sqrt(len(H))),vs_ao=float((total-samples[min(i,1)]).mean()) if i else '',
              paired_se=float((total-samples[min(i,1)]).std(ddof=1)/np.sqrt(len(H))) if i else '',
              peak_outage=float(failures.max()),proof_width=gap if i>=2 else ''))
        for m in range(16):
            details.append(dict(policy=key,terminal=m+1,protected=int(m<K),duration=float(time[m]),
                moment=float(efficiency[m]),average=float(avg[m]),outage=float(failures[m]) if m<K else '',
                se=float(frame[:,m].std(ddof=1)/np.sqrt(len(H)))))
    for i,key in enumerate(('NoRIS','AO')):
        need(abs(rows[i]['mean']-read(HERE.parent/'common-fields/field-18.json')['designs'][key]['mc']['mean'])<1.e-8,
             'matched reference channels')
    return rows,details


def draw(rows):
    c=Canvas(1152,674,'Six hotspot candidates    /    Who gets served?',
       '100 W    •    20 dB satellite factor    •    Ten protected users    •    +3 dB per-slot ratio of mean powers    •    Rates in bit/s/Hz')
    c.label(36,120,'Transmission policy',16,INK,bold=True)
    left=(302,737)
    w=302
    values=[]
    for j,(key,title) in enumerate([('worst_average','Lowest individual mean'),('mean','Hotspot sum rate')]):
        c.label(left[j],120,title,16,INK,bold=True)
        v=max(u[key]for u in rows)
        h=.1 if j==0 else .5
        top=float(np.ceil(v/h)*h)
        values.append((key,top))
        for tick in np.linspace(0.,top,5):
            x=left[j]+w*tick/top
            c.line(x,162,x,554)
            c.label(x,151,f'{tick:.5g}',13,MUTED,'middle')
    for i,r in enumerate(rows):
        y=183+42*i+16*(i>=2)+16*(i>=5)
        col=(ORANGE if i<2 else BLUE if i<5 else GREEN)
        if i in (2,5):c.line(36,y-29,1116,y-29,GREY)
        c.label(36,y+5,r['policy'],15,col,bold=i in (1,4,7,8))
        for x,(key,top) in zip(left,values,strict=True):
            u=r[key]
            end=x+w*u/top
            c.line(x,y,end,y,col,5)
            c.dot(end,y,col,4)
            c.label(x+w+71,y+5,f'{u:.4f}',14,INK,'end')
    c.line(36,580,1116,580)
    c.label(36,610,'Mean rates over the same 1,000 channel draws, weighted by time. The left column takes the minimum after averaging.',15,INK)
    c.label(36,640,'One common phase pattern in every slot, except in the last row. Switching overhead is excluded.',15,MUTED)
    return c.finish()


def collect(folder=HERE):
    choices,info=schedules(folder,HERE.parent/'common-fields/field-18.json')
    rows,clients=verify(choices)
    return dict(schedules=choices,starts=csv_string(info),summary=csv_string(rows),
                users=csv_string(clients),svg=draw(rows))


def same(a,b):
    for x,y in zip(csv.DictReader(io.StringIO(a)),csv.DictReader(io.StringIO(b)),strict=True):
        need(list(x)==list(y),'headers')
        for k in x:
            if x[k]!=y[k]:need(abs(float(x[k])-float(y[k]))<1.e-7,'report cell '+k)


def solve_all(dest):
    dest.mkdir()
    for j,tag in enumerate(LABELS):
        print(tag,derivatives(tag))
        data=[solve(tag,i)for i in range(50)]
        (dest/f'starts-{j}.json').write_text(json.dumps(data,allow_nan=False),encoding='utf8')
    q=collect(dest)
    (dest/'schedules.json').write_text(json.dumps(q['schedules'],allow_nan=False),encoding='utf8')
    for key in ('starts','summary','users'):
        (dest/(key+'.csv')).write_bytes(q[key].encode('utf8'))
    (dest/'balance.svg').write_bytes(q['svg'].encode('utf8'))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--solve',type=Path)
    args=cli.parse_args()
    if args.solve:
        solve_all(args.solve)
    else:
        # Reconstruct the actual stored downlink and the independently
        # regenerated fixed-phase optimum for each chosen set of angles.
        q=collect()
        for key in ('starts','summary','users'):
            same(q[key],(HERE/(key+'.csv')).read_text('utf8'))
        rows,clients=verify(read(HERE/'schedules.json'))
        same(csv_string(rows),q['summary'])
        same(csv_string(clients),q['users'])
        need(draw(rows)==(HERE/'balance.svg').read_text('utf8'),'plot')
        for tag in LABELS:print(derivatives(tag))
        print(q['summary'])
