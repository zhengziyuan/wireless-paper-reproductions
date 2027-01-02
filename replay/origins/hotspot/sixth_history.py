"""A deliberately inconsistent optimizer, isolated for the index sensitivity test."""
import argparse
import json
import numpy as np
from scipy.optimize import minimize
from sixth_term import mixed
from paired_ao import (ROOT,Passive,history,need,physical,check,point,protection)

EXPERIMENTS=(0,10,20)


class Desynchronized(Passive):
    """Keep the supplied derivative even where it disagrees with the value."""
    def solve(self,initial):
        need(len(self.rows)==6,'specific to six users')
        outside=0
        def oracle(a):
            nonlocal outside
            q=mixed(self,a)
            if q['value']is None:
                outside+=1
                # Reject trial steps outside the real log domain.
                return 1.e10,np.zeros(25)
            return q['value'],q['gradient']
        first=mixed(self,initial)
        if first['value']is None:
            # There is no legitimate first objective for this proposal.
            # Do not silently change the random start or its objective.
            return None,dict(steps=0,calls=1,gradient=None,status=-1,passed=False,phase_objective=None,
                   true_gradient=None,outside=1,correction=None,invalid_initial=True,wrong_start=first['wrong'])
        z=minimize(oracle,initial,jac=True,method='L-BFGS-B',
            options=dict(maxiter=250,ftol=1.e-14,gtol=1.e-8,maxls=32))
        r=mixed(self,z.x)
        need(r['value']is not None,'returned outside the real log domain')
        # After a rejected line search recompute both diagnostics at z.x.
        supplied=float(np.linalg.norm(r['gradient']))
        actual=float(np.linalg.norm(r['gradient']+r['delta']))
        return z.x,dict(steps=int(z.nit),calls=int(z.nfev),gradient=supplied,
            status=int(z.status),passed=supplied<=1.e-5,phase_objective=-r['value'],
            true_gradient=actual,outside=outside,correction=r['difference'],invalid_initial=False)


def experiment(scene,db,first=0,last=50):
    need(scene['U']==6 and db in EXPERIMENTS and 0<=first<last<=50,'input')
    rows=[];best=-np.inf
    for i in range(first,last):
        q=history(scene,db,i,True,phase_type=Desynchronized)
        steps=q.pop('history')
        state={k:q.pop(k)for k in ['angles','entering','beam']}
        if q['terminal']>best:
            winner=dict(seed=i,**state)
            best=q['terminal']
        valid=[t for t in steps if not t['invalid_initial']]
        rejected=[[j+1,t['wrong_start']]for j,t in enumerate(steps)if t['invalid_initial']]
        q.update(first=steps[0]['recorded'],direction_pass=sum(v['true_gradient']<=1.e-5 for v in valid),
             undefined=rejected,
             outside=sum(v['outside']for v in steps),line_error=sum(v['status']==2 for v in steps),
             log_error=max((abs(v['correction'])for v in valid),default=None),
             true_peak=max((v['true_gradient']for v in valid),default=None),
             recorded=[round(v['recorded'],9)for v in steps],
             accepted_mask=''.join('1'if v['accept']else '0'for v in steps))
        rows.append(q)
    return dict(db=db,first=first,last=last,trials=rows,winner=winner)


def verify(scene,record):
    x=physical(scene,record['db'],reflected=.04)
    q=max(record['trials'],key=lambda t:t['terminal'])
    s=record['winner']
    need(q['seed']==s['seed'],'selection')
    W=np.array(s['beam']['real'])+1j*np.array(s['beam']['imag'])
    check(x,6,W)
    expected=[q[k]for k in ('terminal','rate','synchronized','noise_included','protected')]
    a,b=[np.array(s[k])for k in ('entering','angles')]
    got=[*point(x,W,6,a),*point(x,W,6,b),protection(x,W,6)]
    need(max(abs(np.array(got)-expected))<1.e-8,'direct readout')
    for i,t in enumerate(record['trials'],record['first']):
        need(all(1<=j<=50 and z<=0. and t['accepted_mask'][j-1]=='0'for j,z in t['undefined']),'invalid proposal')
        need(t['seed']==i and t['steps']==len(t['recorded'])==50,'budget and seeds')
        need(abs(t['terminal']-t['recorded'][-1])<1.e-8 and t['accepted_mask'].count('1')==t['accepted'],
             'end and accept decisions')


def report(root=ROOT):
    data=[];summary=[]
    scene=json.loads((root/'scenes.json').read_bytes())[5]
    for j,db in enumerate(EXPERIMENTS):
        base=json.loads((root/f'diagonal/case-{j*6+5:02}.json').read_bytes())
        need(base['db']==db and base['U']==6,'paired settings')
        mask=[]
        for f in sorted((root/'sixth').glob(f'mixed-{db}-*.json')):
            t=json.loads(f.read_bytes())
            verify(scene,t)
            mask.extend(t['trials'])
        need([v['seed']for v in mask]==list(range(50)),'paired seeds')
        local=[]
        for bad,ok,full in zip(mask,base['scalar']['trials'],base['column']['trials'],strict=True):
            need(abs(bad['first']-ok['recorded'][0])<1.e-8,'same initial solve')
            row=dict(db=db,seed=bad['seed'],invalid_proposals=bad['outside'],
                undefined_starts=len(bad['undefined']),abnormal_search=bad['line_error'],supplied_small=bad['passive_pass'],
                actual_small=bad['direction_pass'],mixed=bad['noise_included'],
                scalar=ok['noise_included'],column=full['noise_included'],
                index_change=ok['noise_included']-bad['noise_included'],
                taps_change=full['noise_included']-ok['noise_included'])
            data.append(row);local.append(row)
        summary.append(dict(db=db,paired_mean=np.mean([r['index_change']for r in local]),
            median=np.median([r['index_change']for r in local]),
            above=sum(r['index_change']>1.e-6 for r in local),below=sum(r['index_change']<-1.e-6 for r in local),
            invalid=sum(r['invalid_proposals']for r in local),undefined_starts=sum(r['undefined_starts']for r in local),
            affected_paths=sum(r['undefined_starts']>0 for r in local),
            line_error=sum(r['abnormal_search']for r in local)))
    return summary,data


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db',type=int,choices=EXPERIMENTS)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=50)
    a=p.parse_args()
    if a.db is None:
        for q in report()[0]:print(q)
    else:
        scene=json.loads((ROOT/'scenes.json').read_bytes())[5]
        rec=experiment(scene,a.db,a.first,a.last)
        verify(scene,rec)
        print(rec['winner']['seed'],max(t['noise_included']for t in rec['trials']))
