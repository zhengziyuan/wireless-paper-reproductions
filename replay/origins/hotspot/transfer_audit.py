"""Certify the separate continuation of every exceptional return.

Keep the original and the paired refit counts as different columns. A
different numerical branch during a scalar replay is a new feasible
candidate, not a continuation of the retained endpoint.
"""
from pathlib import Path
import numpy as np
from channel import link,combine,need
from instant_solver import limits,base_power,downlink,evaluate,residuals
from phase_design import penalty
from trust_phase import derivatives
from transfer import parameters,grid
from transfer_finish import flags
from transfer_check import read
from channel_tables import export

HERE=Path(__file__).resolve().parent


def evaluate_row(cfg,v,q):
    p=cfg['params']
    k=16-cfg['user']
    j=v['draw']
    name=v['method']
    original=float(q['raw'][name][j])
    need(abs(v['original']-original)<1.e-10 and abs(v['delta']-v['before']+original)<1.e-9 and
         v['matched']==(abs(v['delta'])<1.e-6),'first replay')
    a=np.array([v['angles']]);w=np.array([v['shares']])
    need(abs(w.sum()-1.)<=1.e-8 and w.min()>=-1.e-12,'power simplex')
    h,g,b,t=link(cfg,j,j+1)
    h0=base_power(h,k,True)
    amp=name!='Direct'
    z=combine(h,g,b,a)if amp else h
    y=evaluate(h,g,b,a,w,h0,amp)
    W,rates,margin,spent=downlink(z,y,k)
    field=abs(z[0]@W[0])**2
    s=np.diag(field)/(1.+np.sum(field*(1.-np.eye(16)),axis=1))
    r=np.log2(1.+s[k:]).sum()
    power,angular=residuals(y,w,name=='Joint')
    checks=[np.max(abs(s[:k]-p['protected'])),abs(spent[0]-p['P_T']),abs(spent[0]-v['spent']),
            abs(v['margin']-margin[0]),abs(r-v['rate']),abs(r-rates.sum()),
            abs(v['gap']-power[0]),abs(v['angle']-angular[0]),np.max(abs(y['p'][0]-v['prices']))]
    need(max(checks)<1.e-7,'receiver powers and gradients')
    ph=v['phase']
    if name in ('Trust','Normalized'):
        gain=1. if name=='Trust'else np.sqrt(p['P_T']/25.)
        effective=b*np.exp(1j*a[:,None,:])
        _,grad,H=derivatives(z[:,k:]*gain,g*gain,effective,penalty(h*gain,k))
        norm=np.linalg.norm(grad)
        cur=np.linalg.eigvalsh(H).max()
        need(abs(ph['voltage']-gain)<1.e-12 and max(abs(norm-ph['norm']),abs(cur-ph['curvature']))<1.e-6,
             'stage derivatives')
        if ph['passed']:need(max(ph['norm'],ph['curvature'])<=1.e-6,'stage stop')
    else:
        need(ph is None and name=='Joint','algorithm')
    history=[u['physical']for u in v['path']]
    need(len(history)==v['steps']+1 and v['steps']<=40 and abs(history[-1]-r)<1.e-7 and
         np.all(np.diff(history)>=-1.01e-10),'last step')
    if not ph:need(abs(history[0]-v['before'])<1.e-7,'local joint solve')
    status=max(v['gap'],v['angle'])<=1.e-5
    need(status==(v['status']=='tolerance')and v['passed']==(status and(not ph or ph['passed'])),
         'final stop')
    return dict(case=v['case'],panel=v['panel'],index=v['index'],method=name,draw=j,
        original=original,delta=v['delta'],matched=v['matched'],after_stage=history[0],rate=v['rate'],
        difference=v['rate']-original,gap=v['gap'],angle=v['angle'],
        phase_norm=ph['norm']if ph else None,phase_curvature=ph['curvature']if ph else None,
        limit=v['status'],steps=v['steps'],passed=v['passed'],max_error=max(checks))


def audit(root=HERE):
    states={}
    for p in sorted((root/'transfer-limits').glob('cases-*.json')):
        for v in read(p):
            id_=(v['case'],v['method'],v['draw'])
            need(id_ not in states,'duplicated exception')
            states[id_]=v
    lines=[];counts=[]
    for j,(panel,index)in enumerate(grid()):
        base=read(root/f'transferred/case-{j:02d}.json')
        need(base['panel']==panel and base['index']==index,'linked input')
        cfg=parameters(panel,index)
        p=cfg['params']
        with limits(p['P_T'],p['protected']):
            for mode,i in flags(base):
                v=states.pop((j,mode,i))
                need(v['panel']==panel and v['index']==index,'same experiment')
                lines.append(evaluate_row(cfg,v,base))
        for mode,stats in base['methods'].items():
            if mode=='Alternating':continue
            subset=[v for v in lines if v['case']==j and v['method']==mode]
            rec=[v for v in subset if v['passed'] and v['matched']]
            need(len(subset)+stats['stops']==base['n']==1000,'all trials')
            effect=sum(z['difference']for z in rec)/base['n']
            counts.append(dict(case=j,panel=panel,index=index,method=mode,flagged=len(subset),
               matched=sum(u['matched']for u in subset),passed=sum(u['passed']for u in subset),
               both=len(rec),change=effect,original=stats['mean']['mean'],
               refit=stats['mean']['mean']+effect))
    need(not states,'extra exception')
    totals=dict(flagged=len(lines),effects=len(counts),
         matched=sum(v['matched']for v in lines),passed=sum(v['passed']for v in lines),
         both=sum(v['both']for v in counts),largest=max(abs(v['change'])for v in counts),
         error=max(v['max_error']for v in lines))
    return totals,export(lines),export(counts)


if __name__=='__main__':
    import csv,io
    def compare_tables(data,file):
        saved=csv.reader(io.StringIO(file.read_text('utf8')))
        for x,y in zip(csv.reader(io.StringIO(data)),saved,strict=True):
            for u,v in zip(x,y,strict=True):
                if u!=v:need(abs(float(u)-float(v))<1.e-7,'changed numerical results')
    totals,results,shifts=audit()
    compare_tables(results,HERE/'transfer-refit.csv')
    compare_tables(shifts,HERE/'transfer-shifts.csv')
    print(totals)
