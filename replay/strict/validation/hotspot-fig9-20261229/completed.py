"""Audit the separate continuations and the first aperture setting."""
import math
import statistics
import numpy as np
from instant import read_batch,read,HERE,SCHEMES,REL,TOL,GRAD,need,close,physical,numerical,terminal
from rebuild import norm,scene,decode,evaluate

IDS=[356,398,403,824]


def criterion(f,x):
    """Matrix differential of the two-stage objective in local angle coordinates."""
    c=f['direct']+np.einsum('kmn,m->kn',f['cascade'],x)
    t=f['nhu']/np.linalg.norm(f['nhu'],axis=1,keepdims=True)
    A=np.eye(16)-t.conj().T@t
    G=c@c.conj().T
    np.fill_diagonal(G,0.)
    value=np.linalg.norm(c@A)**2-.5*np.linalg.norm(G)**2
    d=c@A@A.conj().T-G@c
    gradient=2*np.real(1j*x*np.einsum('kn,kmn->m',d.conj(),f['cascade']))
    return float(value),float(np.linalg.norm(gradient))


def validate_history(h,tag):
    z=[(b-a)/max(abs(a),1e-12) for a,b in zip(h,h[1:])]
    need(1<=len(z)<=200 and all(np.isfinite(h)) and np.min(np.diff(h))>=-TOL,'increments')
    need(all(v>=REL for v in z[:-1]) and z[-1]<REL,tag+' first stop')
    return z


def endpoint(f,q,method):
    if method=='NoRIS':
        x=np.zeros(25,dtype=complex)
    else:
        x=f['phi0'] if method=='RandRIS' else decode(q['phi'])
        need(norm(abs(x)-1)<1e-10,'unit phase')
    s,r,p,_=evaluate(f,x,decode(q['w']))
    obs=q['observation']
    need(physical(obs) and norm(np.r_[p,r,s]-obs)<1e-8,'independent terminal evaluation')
    if method=='TwoStage':
        v,g=criterion(f,x)
        close(v,q['phase'][-1],'criterion')
        need(abs(g-q['stops'][4])<1e-10 and g<=GRAD,'tangent gradient')
    return r

def complete(p,tail,bench,prefix,cfg):
    f,_=scene(cfg,p['prior'])
    i=tail['index']
    need(i==bench['index']==p['index'] and i in IDS,'sample identity')
    need(bench['initial_error']<1e-10,'initialization')
    h=tail['history']
    need(h[:p['iteration']]==p['history'],'retained prefix')
    need(tail['converged'] and all(numerical(tail['checks'])),'AO convergence')
    delta=validate_history(h,'AO')
    rates=[]
    for n,r in enumerate(tail['tail'],p['iteration']):
        phi=r['phase']
        need(n==r['step'] and r['active'] in ('optimal','optimal_inaccurate'),'steps')
        close(delta[n-1],r['relative'],'step change')
        need(0<=phi['gap']<=1e-7 and phi['dual_min']>=-1e-12 and phi['eigen_min']>=-1e-11
             and phi['diag_error']<1e-11 and phi['candidates']==1000,'full lifted checks')
        need(phi['incumbent']<=phi['rounded']<=phi['upper']+1e-7 and phi['rounded']<=h[n]+TOL,'phase bound')
    need(n==len(h)-1 and tail['checks'][3]==2*n,'remaining AO steps')
    close(endpoint(f,tail['final'],'AO'),h[-1],'final AO rate')
    for name in SCHEMES[1:4]:
        row=bench[name]
        y=endpoint(f,row,name)
        need(terminal(row['stops']) and all(numerical(row['checks'])),'comparator gates')
        d=validate_history(row['history'],name)
        need(len(d)==row['stops'][0]==row['checks'][3],'comparator step count')
        close(y,row['history'][-1],'comparator rate')
        close(d[-1],row['stops'][1],'terminal relative change')
        rates.append(row['observation'][1])

    for cap in (20,100):
        record=tail[f'AO{cap}']
        value=h[min(cap,n)]
        if record is None:
            need(cap==20 and i in (398,403) and prefix['index']==i,'missing phases')
            # Protected channels are direct. The phase subproblem changes no
            # protected SINR or transmit power when W is held fixed.
            need(prefix['step']==20 and prefix['accepted'] and prefix['physical_violation']*100<TOL
                 and 0<=prefix['physical_violation'] and all(numerical(prefix['solver'])),
                 'fixed beamformer residual')
            close(value,prefix['rate'],'stored step 20 value')
        elif 'w'in record:
            close(value,endpoint(f,record,'AO'),'budget solution')
        else:
            need(record['source']=='active_input' and i==824 and cap==20 and physical(record['observation']),
                 'stored endpoint')
            close(value,record['observation'][1],'stored observation')
        rates.append(value)
    return [h[-1],*rates]


def integrate(records,baselines,active):
    earlier=read_batch(4000)
    cfg=read(HERE/'setup.json')
    p=read(HERE/'recovery.json')['records']
    totals=[]
    replacements=[]
    for i,row in enumerate(earlier):
        if i in IDS:
            need(row['status']=='failed','preserve original outcome')
            j=IDS.index(i)
            vals=complete(p[j],records[j],baselines[j],active.get(str(i)),cfg)
            replacements.append(vals)
        else:
            need(row['flags'][-1],'earlier full success')
            vals=[x[1]for x in row['observations']]
        totals.append(vals)
    need(len(totals)==1000 and len(replacements)==4 and len(records)==len(baselines)==4,'population')
    added=[r['phase'] for t in records for r in t['tail']]
    return dict(elements=4000,earlier_valid=996,earlier_failures=IDS,replacements=replacements,
                completed=1000,orders=SCHEMES,means=[statistics.fmean(c) for c in zip(*totals,strict=True)],
                errors=[statistics.stdev(c)/math.sqrt(len(c)) for c in zip(*totals,strict=True)],
                prefix_bounds=active,phase_steps=len(added),largest_gap=max(r['gap']for r in added),
                new_solver_warnings=sum(r['active']=='optimal_inaccurate'for t in records for r in t['tail'][1:])+
                  sum(q[k]['checks'][2]for q in baselines for k in SCHEMES[1:4]),
                all_seven_apertures=False,paper_pass=False)


def verify():
    q=read(HERE/'completed.json')
    a=[read(HERE/f'tail-{i}.json')for i in IDS]
    b=[read(HERE/f'baselines-{i}.json')for i in IDS]
    s=integrate(a,b,q['prefix_bounds'])
    for name in ('means','errors'):
        need(norm(np.array(s[name])-q[name])<1e-11,'1000 input statistics')
        q[name]=s[name]
    need(s==q,'restored aggregate')
    return q


if __name__=='__main__':
    summary=verify()
    print('First setting, 996 earlier successes and four separate continuations')
    for k,mean,se in zip(summary['orders'],summary['means'],summary['errors'],strict=True):
        print(k,mean,se)

