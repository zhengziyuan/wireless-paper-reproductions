"""Check physical units, per-draw summaries and sampled beam matrices."""
from pathlib import Path
import numpy as np
from check_bank import aligned,read
from instant_study import stats,decode
from instant_solver import limits,downlink,evaluate,residuals
from phase_design import penalty
from trust_phase import derivatives
from transfer import grid,parameters,generate,check,describe
from physical_sweep import BASIC
from channel import need,combine

ROOT=Path(__file__).resolve().parent
DIR=ROOT/'transferred'


def solution(key,j,m,cfg,z):
    h,g,b,t,p=[v[j:j+1]for v in z]
    k=16-cfg['user']
    W=decode(m['beam'])
    s=np.array(m['weights'])[None,:]
    a=np.array(m['angles'])[None,:]
    need(abs(s.sum()-1)<1.e-9 and s.min()>=0,'share')
    if key=='Direct':need(abs(a).max()==0.,'inactive surface')
    if key=='Random':need(abs(a-t).max()<1.e-9,'random surface')
    beam=combine(h,g,b,a)if key!='Direct'else h
    signal=abs(beam[0]@W)**2
    target=cfg['params']['protected']
    ratio=np.diag(signal)/(1.+(signal*(1.-np.eye(16))).sum(axis=1))
    y=evaluate(h,g,b,a,s,p,key!='Direct')
    new,rates,_,_=downlink(beam,y,k)
    g1,g2=residuals(y,s,key in ('Alternating','Joint'))
    errors=[np.max(abs(ratio[:k]-target)),
            abs((abs(W)**2).sum()-cfg['params']['P_T']),
            np.max(abs(np.log2(1.+ratio[k:])-m['rates'])),
            np.max(abs(y['p'][0]-m['prices'])),
            np.max(abs(new[0]-W)),np.max(abs(rates[0]-m['rates'])),
            abs(g1[0]-m['gap']),abs(g2[0]-m['angle'])]
    phase=0.
    if key in ('Trust','Normalized'):
        d=1. if key=='Trust'else np.sqrt(cfg['params']['P_T']/25.)
        field=b*np.exp(1j*a[:,None,:])
        _,grad,H=derivatives(beam[:,k:]*d,g*d,field,penalty(h*d,k))
        phase=max(np.linalg.norm(grad),np.linalg.eigvalsh(H).max())
    return errors,phase


def verify(i,folder=DIR):
    q=read(folder/f'case-{i:02d}.json')
    panel,index=grid()[i]
    need(q['panel']==panel and q['index']==index and q['n']==1000,'setting')
    cfg=parameters(panel,index)
    aligned(describe(cfg),q['description'])
    names=set(BASIC)
    if panel!='scale':names.add('Normalized')
    need(set(q['raw'])==names|{'AO20'} and set(q['methods'])==names,'schemes')
    info=q['description']
    obs=[]
    with limits(info['watts'],info['threshold']):
        z,ids,admit=generate(cfg,q['n'])
        aligned(q['admission'],admit)
        for k,v in q['methods'].items():
            values=np.array(q['raw'][k])
            need(values.shape==(len(ids),) and min(values)>=0.,'trial population')
            aligned(stats(values),v['mean'])
            need(v['min_margin']>-1.e-8 and v['max_error']<1.e-7,'downlink')
            need(abs(sum(v['user'])-values.mean())<1.e-7,'user totals')
            failed=set(v['blocked']+v['limited'])
            need(len(failed)+v['stops']==len(ids)and failed.issubset(ids)and
                 not set(v['blocked'])&set(v['limited']),'stops')
            if k in ('Trust','Normalized'):
                s=v['phase']
                need(min(s['active_pass'],s['phase_pass'])>=v['stops'],'two stages')
            for a,j in zip(v['samples'],(0,17),strict=True):
                need(a['draw']==ids[j] and abs(sum(a['rates'])-values[j])<1.e-8,'selected beam')
                err,norm=solution(k,j,a,cfg,z)
                need(max(err)<1.e-5,'state')
                if a['draw']not in failed:
                    need(max(a['gap'],a['angle'])<1.001e-5 and norm<1.01e-6,'residual')
                obs.append(err)
        if panel in ('4a','4b') and index==6:
            users=read(folder/f'users-{i:02d}.json')
            need(users.keys()==q['raw'].keys(),'distributions')
            for k,t in users.items():
                need(np.max(abs(np.sum(t,axis=1)-q['raw'][k]))<1.e-8,'user check')
                if k!='AO20':
                    path=q['methods'][k]['mean_path']
                    need(np.min(np.diff(path))>=-1.e-8 and abs(path[-1]-np.mean(q['raw'][k]))<1.e-8,
                         'trajectory')
        need(min(np.array(q['raw']['Alternating'])-q['raw']['AO20'])>=-1.e-8,'continuation')
    return dict(setting=i,draws=len(ids),states=len(obs),max_error=np.max(obs,axis=0).tolist())


def summarize(folder=DIR):
    results=[verify(i,folder)for i in range(len(grid()))]
    return dict(cases=len(results),draws=sum(t['draws']for t in results),
           beams=sum(t['states']for t in results),
           max_error=np.max([t['max_error']for t in results],axis=0).tolist())


if __name__=='__main__':
    aligned(check(),read(ROOT/'transfer-admission.json'))
    result=summarize()
    record=read(ROOT/'transfer-checks.json')
    for k in ['draws','cases','beams']:need(result[k]==record[k],k)
    print(result)
