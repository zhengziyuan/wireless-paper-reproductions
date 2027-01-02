"""A paired 2 x 2 check at the negative MRT contrast in the short sample.

Use the same archived and fresh scattering innovations in two coordinate
systems. No position, Rician parameter or power policy is changed.
"""
from pathlib import Path
import csv
import io
import sys
import json
import argparse
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from canonical import (require, designs, population, load_bank, steering, root, replay, powered,
                       scalar_rates, exchange, TOL, ROOT)
from matched_fast import retrieve, selected

KEY = 'k-6-5'
MODES = ('archived', 'mapped', 'physical', 'aligned')
LABELS = ('proportional', 'mrt', 'equal', 'zf')


def inputs(bank, ids, mode):
    pos, params = designs(KEY, ids)
    n, m, k, p = [params[t] for t in ('n', 'm', 'kappa', 'power')]
    require(n == 6 and m == 5 and abs(10*np.log10(k)+15.)<1.e-10 and p==1.,'setup')
    count = 10 if mode in MODES[:2] else 1000
    u,b,z=population(bank,n,m,ids,fresh=count if count==1000 else 0)
    L = steering(pos,u[:,None])*np.sqrt(b[:,None,None,:])
    if mode in ('aligned','mapped'):
        L,U,e=root(L)
    h = (np.sqrt(k)*L[:,:,None]+z[:,None])/np.sqrt(1.+k)
    return h


def original():
    pair=retrieve(KEY)
    known=[]
    for side in ('fixed','mobile'):
        x=selected(pair[side]).copy()
        for r in pair[side]['changes']:
            x[r['id']]=r['power']
        known.append(x.reshape(50,10,5))
    return np.stack(known,axis=2)


def run(bank, ids, mode, known=None):
    require(mode in MODES, 'coupling')
    H = inputs(bank,ids,mode)
    size,_,n,_,_=H.shape
    if known is not None:
        known = known[ids]
        require(known.shape==(size,n,2,5),'power data')
    values=[]; solutions=[]; repairs=[]; gaps=[]
    for i in range(2):
        a=H[:,i].reshape(-1,6,5)
        b=H[:,2 if i else 0].reshape(-1,6,5)
        zf=scalar_rates(b,1.)
        mrt=scalar_rates(a,1.)['MRT']
        if known is None:
            x,v,g,r,_=powered(a,1.)
        else:
            x=known[:,:,i].reshape(-1,5)
            v,err=replay(a,x)
            r=None
            g=float(max(err))
        require(min(v-mrt)>=-1.e-7 and g<=TOL and np.max(abs(x.sum(1)-1))<=1.e-9,
                'matched and feasible allocation')
        repairs.append(r)
        gaps.append(g)
        values.extend([mrt,v,zf['ZF'],zf['water']])
        solutions.append(x.reshape(size,n,5))
    return (np.stack(values,axis=1).reshape(size,n,8),np.stack(solutions,axis=2),
            dict(start=int(ids[0]),end=int(ids[-1])+1,repairs=repairs,gaps=gaps))


def compact(mode, values):
    n=10 if mode in MODES[:2] else 1000
    require(values.shape==(50,n,8),'balanced panel')
    means=values.mean(axis=1)
    diff=values[:,:,4:]-values[:,:,:4]
    bins=diff.reshape(50,-1,10,4).mean(axis=2)
    return dict(mode=mode,layout=means.tolist(),blocks=bins.mean(axis=0).tolist(),
        sd=diff.std(axis=1,ddof=1).tolist(),cluster=bins.std(axis=0,ddof=1).tolist())


def report(items):
    require([t['mode'] for t in items]==list(MODES),'order')
    raw=list(csv.DictReader((ROOT/'controls/per-layout.csv').read_text('utf8').splitlines()))
    old=np.array([[float(v[site+'_'+k])for site in ('fixed','mobile') for k in LABELS]
               for v in raw if v['key']==KEY])
    other=json.loads((HERE.parent/'results'/(KEY+'.json')).read_text('utf8'))
    check=np.array([r['means'] for r in other['rows']])
    require(np.max(abs(old-items[0]['layout']))<1.e-7 and
            np.max(abs(check-items[-1]['layout']))<1.e-7, 'previous endpoint')
    rows=[]
    for mode,result in zip(MODES,items,strict=True):
        d=np.array(result['layout'])
        single=d[:,4:]-d[:,:4]
        block=np.array(result['blocks'])
        require(d.shape==(50,8) and np.max(abs(single.mean(0)-block.mean(0)))<1.e-8,
                'block aggregation')
        n=len(block)
        if n==1:
            require(np.max(abs(np.array(result['cluster'])[0]-single.std(0,ddof=1)))<1.e-8,'one block')
        for j,label in enumerate(LABELS):
            se=single[:,j].std(ddof=1)/np.sqrt(50)
            draws=block[:,j]
            cluster=np.array(result['cluster'])[:,j]/np.sqrt(50)
            rows.append(dict(mode=mode,policy=label,draws=10*n,estimate=draws.mean(),se=se,
                conditional=np.linalg.norm(np.array(result['sd'])[:,j])/(50*np.sqrt(10*n)),
                below=int((draws<0.).sum()),total=n,
                below_196=int((draws<-1.96*cluster).sum()),
                above_196=int((draws>1.96*cluster).sum()),
                minimum=draws.min(),maximum=draws.max(),
                block_sd=draws.std(ddof=1) if n>1 else ''))
    buffer=io.StringIO()
    writer=csv.DictWriter(buffer,fieldnames=rows[0].keys(),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--solve',type=Path)
    cli.add_argument('--mat',action='store_true')
    args=cli.parse_args()
    if args.solve:
        bank=load_bank()
        args.solve.mkdir()
        result=[]
        for mode in MODES:
            fixed=original() if mode=='archived' else None
            vals=[]
            for i in range(0,50,2):
                ids=np.arange(i,i+2)
                v,p,log=run(bank,ids,mode,fixed)
                vals.append(v)
                if args.mat:
                    exchange(args.solve/f'{mode}-{i:02d}.mat',ids=ids,weights=p)
            x=compact(mode,np.concatenate(vals))
            (args.solve/(mode+'.json')).write_text(json.dumps(x,allow_nan=False),encoding='utf8')
            result.append(x)
        text=report(result)
        (args.solve/'contrasts.csv').write_bytes(text.encode('utf8'))
    else:
        data=[json.loads((HERE/(t+'.json')).read_text('utf8')) for t in MODES]
        text=report(data)
        for x,y in zip(csv.DictReader(io.StringIO(text)),
                       csv.DictReader((HERE/'contrasts.csv').read_text('utf8').splitlines()),strict=True):
            for k in x:
                if x[k]!=y[k]:require(abs(float(x[k])-float(y[k]))<1.e-8,k)
    print(text,end='')


if __name__=='__main__':
    main()
