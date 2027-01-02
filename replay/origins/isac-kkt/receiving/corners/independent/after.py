"""Seven supplementary controls and their own E2 and guarded certificates."""
import argparse
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from angle_inputs import HERE,controls,csv_rows,read,require
from angle_review import encode,table
from bounded import restore
from correction import geometry,limits
from field_check import receiver
from guard_check import LABEL,row_data
from linear_check import LEVEL,solution


def cases():
    source = list(controls())
    entries = [r for r in csv_rows(HERE/'correction.csv') if r['stage']=='corrected']
    corrected = read(HERE/'corrected.json')
    bounded = {int(a['number']):(a,b,j+14) for j,(a,b) in enumerate(zip(
               csv_rows(HERE/'bounded.csv'),read(HERE/'bounded.json'),strict=True))}
    for k,(a,b) in enumerate(zip(entries,corrected,strict=True),7):
        i = int(a['number'])
        if int(a['clear'])==0:
            a,b,k = bounded[i]
        require(i==b['number'] and int(a['clear'])==1,'verified supplementary control')
        p = source[i-1][0]
        yield dict(p,w=restore(b['w']),phase=restore(b['phase']),angles=np.array(b['angles'])),a,k


def one(p,a,k,prior,first,fields,saved):
    i = p['number']
    measured = receiver(p,geometry(p),p['angles'],{})
    measured.update(angles=p['angles'],limits=limits(p))
    for name in ('utility','rate','nmse','w_residual','phase_residual'):
        require(abs(measured[name]-float(a[name]))<1.e-7,'physical replay')
    keys = ('angles','limits','v','overlap','gradient','targetGradient','edges')
    if saved is None:
        if fields is None:
            q = {key:measured[key] for key in keys}
        else:
            u = fields[k]
            require(u['id']==p['setting'] and u['seed']==p['seed'] and u['clear'],'native identity')
            q = {key:u[key] for key in keys}
        q['number'] = i
        bound,prices,vector = solution(q,2,p)
        q['directions'] = {LABEL:vector}
        lo,hi = bound['lower'],bound['upper']
        dual = [r['new_price'] for r in prices]
    else:
        q = saved['linear']
        lo,hi,dual = (saved[z] for z in ('lower','upper','prices'))
    require(q['number']==i,'supplementary proof identity')
    for key in keys:
        x,y = np.asarray(q[key]),np.asarray(measured[key])
        if key=='edges':
            x = x.reshape(-1,7)
        tol = 1.e-14 if key in ('edges','v','angles','limits') else 1.e-7
        require(x.shape==y.shape and np.allclose(x,y,atol=tol,rtol=tol),'field '+key)
    prior0 = dict(number=i,stage=a['stage'],id=int(a['id']),seed=int(a['seed']),lower=lo,upper=hi)
    result,proof = row_data(p,q,prior0,[dict(new_price=z) for z in dual],None if saved is None else saved['guard'])
    certificate = dict(linear=q,lower=lo,upper=hi,prices=dual,guard=proof)
    expose = dict(number=i,id=p['setting'],seed=p['seed'],method=a['stage'],
                  utility_before=first['utility'],utility_after=a['utility'],gain=a['decimal_gain'],
                  rate_before=first['rate'],rate_after=a['rate'],
                  nmse_before=first['nmse'],nmse_after=a['nmse'],step=a['step'],
                  ordinary=a['ordinary'],side=a['side'],micro=a['micro'],tick=a['tick'],
                  before_lower=prior['refined_lower'],before_upper=prior['refined_upper'],
                  e2_lower=lo,e2_upper=hi,all_upper=result['all_upper'],
                  band_lower=result['band_lower'],band_upper=result['band_upper'],
                  refined_lower=result['refined_lower'],refined_upper=result['refined_upper'])
    return expose,certificate


def process(folder=HERE,generate=False,native=None):
    fields = None if native is None else loadmat(native,simplify_cells=True)['audit']
    if fields is not None:
        require(generate and len(fields)==16,'16-field native replay')
    prior = {int(q['number']):q for q in csv_rows(HERE/'guard.csv')}
    first = {int(q['number']):q for q in csv_rows(HERE/'controls.csv')}
    outputs = []
    cert = []
    saved = [None]*7 if generate else read(folder/'seven-proof.json')
    for (p,r,k),old in zip(cases(),saved,strict=True):
        i = p['number']
        row,proof = one(p,r,k,prior[i],first[i],fields,old)
        outputs.append(row)
        cert.append(proof)
    report = dict(examples=len(outputs))
    for key in ('e2','band','refined'):
        report[key] = dict(below=sum(q[key+'_upper']<LEVEL for q in outputs),
                           above=sum(q[key+'_lower']>=LEVEL for q in outputs),
                           max_upper=max(q[key+'_upper'] for q in outputs),
                           max_width=max(q[key+'_upper']-q[key+'_lower'] for q in outputs))
    out = {'seven.csv':table(outputs),'seven-proof.json':encode(cert),'seven.json':encode(report)}
    if generate:
        folder.mkdir(parents=True,exist_ok=False)
        for name,b in out.items():
            with (folder/name).open('xb') as f:
                f.write(b)
    else:
        for name,b in out.items():
            require((folder/name).read_bytes()==b,name)
    return report


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--new',type=Path)
    cli.add_argument('--native',type=Path,help='supplementary MATLAB field exchange from check_correction')
    cli.add_argument('--check',type=Path,default=HERE)
    args = cli.parse_args()
    print(process(args.new or args.check,args.new is not None,args.native))
