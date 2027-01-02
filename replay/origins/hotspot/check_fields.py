"""Re-evaluate selected statistical states before aggregation.

Use a per-beam field expansion and common random numbers, including the
receivers assigned zero power. No optimizer, phase proxy or sample score
determines the selected restart in this check.
"""
from pathlib import Path
import json
import numpy as np
from channel import need,link,wave
from shared_model import config,interval,HERE,P,HIGH
from shared_study import METHODS,verify_gradient
from coverage_probability import unpack
from frame_outage import rates


def equivalent_powers(cfg,w,phi,reflect):
    h,r,l=wave(cfg)
    beta=cfg['beta']
    k=16-cfg['user']
    mu=h*l*np.sqrt(beta/(1+beta))
    var=l**2/(1+beta)
    # Site i sees each beam through a direct link and a sum over cells.
    coh=mu@w
    diffuse=var@(abs(w)**2)
    gain=abs(coh[:16])**2+diffuse[:16]
    if reflect:
        # Multiply independent surface and satellite fields. For a given
        # beam and cell the incoherent terms are Var(R)*E|G w|²
        # and |E(R)|²*Var(G w). This formulation needs no moment matrices.
        b=cfg['gain']**2/2
        main=(r*phi)*np.sqrt(b)@coh[16:]
        scatter=(b*(abs(coh[16:])**2+2*diffuse[16:])).sum(axis=0)
        gain[k:]=abs(coh[k:16]+main)**2+diffuse[k:16]+scatter
    return gain


def review(row,cfg,draws):
    u=row['U'];k=16-u;t=row['target']
    active=row.get('active',list(range(k)))
    inactive=sorted(set(range(k))-set(active))
    errors=[];stops=0;draw_count=0
    need(len(active)==len(set(active))>0 and all(j in range(k)for j in active),'active users')
    need(set(row['designs'])==set(METHODS)and row['starts']==50,'schemes')
    for m,a in row['designs'].items():
        W=unpack(a['W']);p=unpack(a['phase'])
        need(W.shape==(16,16)and p.shape==(25,)and np.max(abs(abs(p)-1))<1.e-9,'shape')
        need(np.all(W[:,inactive]==0),'inactive power')
        need(abs(np.linalg.norm(W)**2-P)<1.e-7,'transmit power')
        g=equivalent_powers(cfg,W,p,m!='NoRIS')
        s=g.diagonal().copy();np.fill_diagonal(g,0.)
        y=s/(1.+g.sum(axis=1))
        need(min(y[active])>=t-1.e-8,'protection')
        obj=np.log2(1.+y[k:]).sum()
        errors.extend([abs(obj-a['score']),max(abs(y-a['sinr']))])
        need([x['seed']for x in a['trials']]==list(range(50)),'starts')
        for trial in a['trials']:
            ok=trial['active_gap']<=1.e-5 and trial['phase_norm']<=1.e-6
            if m=='AO':
                ok=ok and trial['change'] is not None and trial['change']<1.e-4
            need(ok==trial['stopped'] and trial['power_error']<1.e-7
                 and trial['protection_margin']>=-1.e-8,'exit')
            stops+=int(ok)
        best=int(np.argmax([r['score']for r in a['trials']]))
        need(a['index']==best and a['trials'][best]['score']==a['score'],'moment choice')
        sinr=rates(draws,W,p,k,m)
        rt=np.log2(1.+sinr)
        total=rt[:,k:].sum(axis=1);v=a['mc']
        need(len(total)==1000 and all(x is None for i,x in enumerate(v['outage'])if i in inactive),'MC')
        draw_count+=len(total)
        errors.extend([max(abs(total-v['samples'])),max(abs(rt.mean(axis=0)-v['users'])),
                       abs(total.mean()-v['mean']),abs(total.std(ddof=1)/np.sqrt(len(total))-v['se']),
                       max(abs((sinr[:,active]<t).mean(axis=0)-[v['outage'][i]for i in active]))])
    need(max(errors)<1.e-7,'independent rates')
    return stops,draw_count,float(max(errors))


def verify(folder=HERE):
    cache={}
    derivative=[]
    for db in (0,10,20):
        for u in range(1,7):
            derivative.extend(verify_gradient(config(db,u))['directional'])
    result={}
    for tag,stem,count in [('field','common-fields',19),('slot','frames',39)]:
        files=sorted((folder/stem).glob(tag+'-*.json'))
        need(len(files)==count,tag)
        stops=total=0;error=0.
        for i,f in enumerate(files):
            q=json.loads(f.read_bytes())
            need(f.name==f'{tag}-{i:02d}.json','order')
            db,u=q['db'],q['U']
            if tag=='field':
                j=min(i,17)
                key='requested' if i==18 else 'common'
                need((db,u,q['profile'])==(j//6*10,1+j%6,key),'profile')
                g=interval(db,folder)[u-1]['profiles'][key]
                need(g['feasible'] and q['target']==g['target'],'contract')
            else:
                need(abs(q['target']-HIGH)<1.e-12 and q['scene']==6*(db//10)+u-1,'slot contract')
            cfg=config(db,u)
            if (db,u)not in cache:
                if len(cache)==2:cache.pop(next(iter(cache)))
                cache[db,u]=link(cfg,0,1000)[:3]
            st,draw,err=review(q,cfg,cache[db,u])
            stops+=st;total+=draw;error=max(error,err)
        result[tag]=dict(designs=count*3,starts=count*150,stopped=stops,max_error=error,draws=total)
    result['largest_phase_difference']=max(derivative)
    return result


if __name__=='__main__':
    print(verify())
