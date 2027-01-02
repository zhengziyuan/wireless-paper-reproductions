"""Why can two 20 dB, 100 W reconstructions disagree about feasibility?

The two source scenarios are physical reconstructions. The other six
matrices are controlled numerical combinations, not proposed locations.
"""
import json
from itertools import product
import math
import numpy as np
from shared_model import config,model,HERE,HIGH,need,bracket,audit,adj
from corrected_rows import write_table

CASE13='hotspot-fig10-case13-20261229/python/inputs.json'
CASE=HERE.parents[1]/'strict'/'validation'/CASE13


def pieces(h,d):
    h=np.asarray(h,complex);d=np.asarray(d,float)
    need(h.shape==d.shape==(15,16) and np.all(d>0),'link dimensions')
    amplitude=abs(h)
    need(np.max(abs(amplitude**2/d-100.))<1.e-8,'satellite Rician factor')
    r=np.linalg.norm(h,axis=1)[:,None]
    return r,amplitude/r,h/amplitude


def sources(path):
    q=json.loads(path.read_bytes())
    t=q['mean_inputs']
    need([q[k]for k in ('U','K','N','M','satellite_db','ground_db','nhu_db','total_power_w','noise')]
         ==[1,15,16,25,20,0,3,100,1],'first scenario')
    h=t['nhu_mean']
    z=model(config(20,1))
    return [pieces(np.array(h['real'])+1j*np.array(h['imag']),t['nhu_variance']),
            pieces(z['nhu_mean'],z['nhu_variance'])]


def field(v,indices):
    s,a,t=[v[i][k]for k,i in enumerate(indices)]
    h=s*a*t
    return h,h.conj()[:,:,None]*h[:,None,:]+((s*a)**2/100.)[:,:,None]*np.eye(16)


def results(path=CASE,stored=None):
    v=sources(path);table=[];proof={}
    for indices in product([0,1],repeat=3):
        code=''.join('AB'[i]for i in indices)
        h,C=field(v,indices)
        need(np.max(abs(C-adj(C)))<1.e-11,'covariance')
        b=bracket(C,100.,tight=True)if stored is None else stored[code]
        audit(C,b)
        need(b['watts']==100. and (HIGH<b['lower']or b['upper']<HIGH),'separation')
        proof[code]=b
        d=np.linalg.norm(h,axis=1)
        W=h/d[:,None]
        g=abs(W@adj(W))**2
        correlations=g[np.triu_indices(15,1)]
        energy=(d**2)*1.01
        table.append(dict(control=code,norm=code[0],pattern=code[1],phase=code[2],
            watts=100,minimum_energy=min(energy),maximum_energy=max(energy),
            mean_pair_overlap=np.mean(correlations),largest_pair_overlap=max(correlations),
            lower=b['lower'],upper=b['upper'],width=b['width'],
            guaranteed_db=10*math.log10(b['lower']),protectable=bool(HIGH<=b['lower'])))
    need(proof['AAA']['lower']>HIGH>proof['BBB']['upper'],'separate results')
    recorded=json.loads((HERE/'common-limit-20.json').read_bytes())[0]['bounds'][1]
    need(max(proof['BBB']['lower'],recorded['lower'])<min(proof['BBB']['upper'],recorded['upper']),
         'second model')
    return proof,table


if __name__=='__main__':
    p=json.loads((HERE/'case13-geometry.json').read_bytes())
    _,table=results(stored=p)
    import csv
    with (HERE/'case13-geometry.csv').open(encoding='utf8')as f:
        for a,b in zip(csv.DictReader(f),table,strict=True):
            need(set(a)==set(b),'columns')
            for k,t in b.items():
                if isinstance(t,(str,bool)):need(a[k]==str(t),k)
                else:need(math.isclose(float(a[k]),float(t),abs_tol=1.e-10,rel_tol=2.e-10),k)
    for r in table:print(r['control'],r['guaranteed_db'],r['protectable'])
