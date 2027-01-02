"""Reconstruct instantaneous channels, endpoints and paired summaries offline."""
import json
from pathlib import Path
import numpy as np
from channel import need,config,link,combine
from screen import settings,validate
from instant_solver import P,base_power,scale,diag,evaluate,residuals,downlink
from instant_study import decode,stats,comparisons,MODES
from trust_phase import derivatives
from phase_design import passive,penalty

HERE=Path(__file__).resolve().parent
FOLDER=HERE/'channels'
METHODS=(*MODES,'Trust','Polished')


def read(path):
    return json.loads(path.read_bytes())


def aligned(x,y,tol=1.e-7):
    if isinstance(x,dict):
        need(set(x)==set(y),'fields')
        for k,v in x.items():aligned(v,y[k],tol)
    elif isinstance(x,(list,tuple)):
        need(len(x)==len(y),'length')
        for a,b in zip(x,y):aligned(a,b,tol)
    elif isinstance(x,float):
        need(np.isfinite(x) and np.isfinite(y) and abs(x-y)<tol,'scalar')
    else:need(x==y,'entry')


def rows(panel,index,path=FOLDER):
    name=f'{panel}-{index}.json'
    q=read(path/('panel-'+name))
    x=read(path/('refined-'+name))
    users={}
    if panel=='7' or (panel=='4b'and index==6):
        users=read(path/('users-'+name))
        users.update(read(path/('additional-'+name)))
    return q,x,users


def check_beam(H,G,B,t,base,a,m):
    u=len(a['rates']);k=16-u
    weights=np.array(a['weights'])[None,:]
    W=decode(a['W'])[None,:,:]
    angle=np.array(a['angles'])[None,:]
    price=np.array(a['prices'])[None,:]
    need(np.min(weights)>=0 and abs(weights.sum()-1)<1.e-10 and price.min()>=-1.e-9,'power simplex')
    if m=='Random':need(np.max(abs(t-angle))<1.e-10,'initial random surface')
    if m=='Direct':need(np.max(abs(angle))==0.,'no surface')
    H1=combine(H,G,B,angle)if m!='Direct'else H
    f=scale(H1@W)
    signal=diag(f)
    inter=(f*(1.-np.eye(16))).sum(axis=2)
    r=signal/(1.+inter)
    power=float(scale(W).sum())
    rate=np.log2(1.+r[:,k:])
    need(abs(power-P)<1.e-7 and max(abs(r[0,:k]-2.))<1.e-8,'budget and protected users')
    need(abs(float(rate.sum())-a['value'])<1.e-7 and max(abs(rate[0]-a['rates']))<1.e-7,'physical score')
    y=evaluate(H,G,B,angle,weights,base,m!='Direct')
    new,rr,margin,spent=downlink(H1,y,k)
    gap,res=residuals(y,weights,m in ('Alternating','Joint','Polished'))
    err=(abs(power-P),np.max(abs(r[0,:k]-2.)),abs(float(rate.sum())-a['value']),
         np.max(abs(price-y['p'])),np.max(abs(new-W)),np.max(abs(rr-rate)),
         abs(gap[0]-a['gap']),abs(res[0]-a['angle']))
    need(max(err)<1.e-5,'independent pricing')
    if m=='Trust':
        T=B*np.exp(1j*angle[:,None,:])
        value,g,h=derivatives(H1[:,k:],G,T,penalty(H,k))
        return err,float(np.linalg.norm(g)),float(np.linalg.eigvalsh(h).max())
    return err,None,None


def verify(panel,index,folder=FOLDER):
    q,x,u=rows(panel,index,folder)
    r={**q['methods'],**x['methods']}
    need(set(r)==set(METHODS)and not q['methods'].keys()&x['methods'].keys(),'schemes')
    cfg=config(panel,index)
    need(q['n']==1000 and (panel,index)==(q['panel'],q['index']),'panel')
    need((q['beta'],q['gain'],q['M'],q['layout'],q['users'])==
         (cfg['beta'],cfg['gain'],cfg['M'],cfg['layout'],cfg['user']),'recovered profile')
    H,G,B,t=link(cfg,0,q['n']);k=16-q['users']
    base=base_power(H,k,True)
    ids,gates=validate(H,base,k)
    aligned(gates,q['admission'])
    fields={m:np.array(z)for m,z in {**q['raw'],**x['raw']}.items()}
    passes={}
    err=np.zeros(8)
    need(set(fields)==set(METHODS)|{'AO20','Joint20','Joint100'},'draw totals')
    for z in fields.values():
        need(z.shape==(len(ids),)and np.all(np.isfinite(z)) and min(z)>=0.,'draw population')
    for m,row in r.items():
        blocked=set(row['blocked'])
        capped=set(row['budget'])
        no=blocked|capped
        need(not blocked&capped and no.issubset(ids),'stop identifiers')
        mask=~np.isin(ids,list(no))
        passes[m]=mask
        need(int(sum(mask))==row['stopped'],'stop count')
        v=np.array(row['means'])
        need(len(v)==(101 if m=='Alternating' else 601) and np.min(np.diff(v))>=-1.e-10,'mean trajectory')
        need(abs(v[-1]-fields[m].mean())<1.e-8 and abs(sum(row['per_user'])-v[-1])<1.e-8,'endpoint')
        need(row['max_power_error']<1.e-7 and row['worst_margin']>-1.e-8,'physical checks')
        aligned(stats(fields[m]),row['at_end'])
        need([a['draw']for a in row['samples']]==[int(ids[i])for i in [0,17]],'selected draws')
        for j,a in zip((0,17),row['samples'],strict=True):
            i=ids[j]
            obs,grad,eig=check_beam(*[b[i:i+1]for b in (H,G,B,t,base)],a,m)
            err=np.maximum(err,obs)
            need(abs(fields[m][j]-a['value'])<1.e-7,'stored observation')
            if i not in no:
                need(max(a['gap'],a['angle'])<=1.e-5,'stop residuals')
                if grad is not None:need(max(grad,eig)<1.01e-6,'two-stage curvature')
        if m in ('Joint','Alternating','Polished'):
            need(row['fixed_W_small']<=len(ids) and row['fixed_W_max']>=0,'beam freeze')
    for m,tag,j in [('Joint','Joint20',20),('Joint','Joint100',100),('Alternating','AO20',20)]:
        need(abs(fields[tag].mean()-r[m]['means'][j])<1.e-7,'benchmark checkpoint')
    for m,c in [('TwoStage',q),('Trust',x)]:
        a=c['phase']
        need(a['after']>=a['before']-1.e-7 and not set(a['budget'])&set(a['blocked']),'phase history')
        need(a['active_stopped']>=r[m]['stopped'] and
             a['stops' if m=='TwoStage' else 'stopped']+len(a['budget'])+len(a['blocked'])==len(ids),'phase exits')
    for m,n in [('Alternating','AO20'),('Joint','Joint100'),('Joint100','Joint20'),('Polished','Alternating')]:
        need(min(fields[m]-fields[n])>=-1.e-7,'continuation gains')
    need(abs(r['Polished']['means'][0]-r['Alternating']['means'][-1])<1.e-7 and x['matched']<1.e-7,'warm start')
    aligned(stats(fields['Polished']-fields['Alternating']),x['gain'])
    all_passed=np.logical_and.reduce([passes[m]for m in MODES])
    need(int(all_passed.sum())==q['common_passed'],'paired population')
    if u:
        need(set(u)==set(METHODS)|{'AO20'},'per-user methods')
        for m,v in u.items():
            data=np.asarray(v)
            need(data.shape==(len(ids),6) and np.min(data)>=0. and
                 np.max(abs(data.sum(axis=1)-fields[m]))<1.e-8,'rates by user')
            if m in r:aligned(data.mean(axis=0).tolist(),r[m]['per_user'])
    return dict(errors=err.tolist(),n=len(ids),states=len(METHODS)*2,
                common=q['common_passed'],stops={m:int(sum(passes[m]))for m in METHODS})


def run(folder=FOLDER):
    all_rows=[verify(*v,folder)for v in settings()]
    totals={k:sum(t['stops'][k]for t in all_rows)for k in METHODS}
    return dict(settings=len(all_rows),verified_beams=sum(t['states']for t in all_rows),
                admitted=sum(t['n']for t in all_rows),stops=totals,common=sum(t['common']for t in all_rows),
                error=np.max([t['errors']for t in all_rows],axis=0).tolist())


if __name__=='__main__':
    print(run())
