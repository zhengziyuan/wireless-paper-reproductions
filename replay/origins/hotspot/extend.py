"""Additional two-stage candidates and scheduling at fixed long-term moments."""
import numpy as np
from uplink import need,covariances,Active,adj
from optimize import BUDGET,active_step,ACTIVE_STOP


def phase_match(x,j):
    # Maximize coherent field on the terminal's direct steering vector.
    i=j+x['k']
    d=x['direct'][:,i]
    z=(adj(x['A'])@d)*x['B'][:,j].conj()
    p=np.exp(-1j*np.angle(z))
    need(abs(np.sum(p*z)-np.sum(np.abs(z)))<1.e-8,'coherent alignment')
    return p


def candidates(x,gate):
    trials=[]
    for j in range(x['users']):
        p=phase_match(x,j)
        C,_=covariances(x,p)
        eng=Active(C,x['k'],gate['target'],BUDGET,gate)
        for name,t in [('directed',np.eye(x['users'])[j]),('uniform',np.ones(x['users'])/x['users'])]:
            y,ctrl=active_step(eng,t)
            row=dict(user=j+1,start=name,rate=y['rate'],passed=bool(ctrl['residual']<=ACTIVE_STOP),
                     evaluations=ctrl['evals'],power_gap=float(ctrl['residual']))
            trials.append((row,p,y))
    return trials


def service(x,gate,p):
    C,_=covariances(x,p)
    engine=Active(C,x['k'],gate['target'],BUDGET,gate)
    slots=[engine.solve(row)for row in np.eye(x['users'])]
    rates=np.array([r['rate']for r in slots])
    need(rates.min()>0,'all users served')
    w=1./rates;w/=w.sum()
    equal=w*rates
    need(np.max(abs(equal-equal[0]))<1.e-10,'equal long-run service')
    return dict(rates=rates.tolist(),weights=w.tolist(),common=float(equal[0]),sum=float(equal.sum()),
                power=float(max(z['powers'].sum()for z in slots)),
                margin=float(min(z['ratios'][:x['k']].min()for z in slots)-gate['target']))

