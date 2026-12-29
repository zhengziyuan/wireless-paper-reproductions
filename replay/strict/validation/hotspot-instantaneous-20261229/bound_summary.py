"""Verify every numerical upper certificate and compare only after it is checked."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from chapter_summary import HERE, NINE, FIVE, ORDER, load_rows
from instant import read,need,check
from ceiling import certify
from phase_ceiling import compute as uniform
from bound_packet import reduced,exchange


def strong(cfg,starts,previous,allphase,out=None):
    db=cfg['reported']['kappa_satellite_db']
    direct,z=certify(cfg,starts)
    adaptive=uniform(cfg,starts)
    for q,target in [(direct,previous),(adaptive,allphase)]:
        need(q['sizes']==target['sizes'],'apertures')
        need(np.max(abs(np.array(q['limits'])-target['limits']))<1e-8,'upper bounds')
        need(np.max(abs(np.array(q['means'])-target['means']))<1e-8,'means')
    if out is not None:
        exchange(out/f'fixed-{db}.mat',z)
        for lo in (0,500):
            z,err=reduced(cfg,starts,allphase,lo)
            exchange(out/f'phase-{db}-{lo}.mat',z)


def delta(upper,ordinate,allow):
    gap=ordinate-allow-upper
    return dict(ceiling=upper,reading=ordinate,allowance=allow,margin=gap,outside=gap>1.e-7)


def summarize(db,ref,fixed,adaptive):
    label='4b'if db==20 else '9'
    source=ref['readings'][label]
    f=np.asarray(fixed['limits'])
    a=np.asarray(adaptive['limits'])
    need(f.shape==(1000,1+len(fixed['sizes'][1:]),2) and np.isfinite(f).all() and f.min()>=0,'fixed')
    need(a.shape==(1000,len(adaptive['sizes']))and np.isfinite(a).all()and a.min()>0,'variable')
    need(fixed['sizes']==[0]+adaptive['sizes'] and fixed['minimum_eigenvalue']>1e-10,'prices')
    need(fixed['minimum_available_power']>0 and adaptive['minimum_eigenvalue']>1e-10,'PSD')
    need(np.max(abs(f.sum(axis=2).mean(axis=0)-fixed['means']))<1e-9,'fixed means')
    need(np.max(abs(a.mean(axis=0)-adaptive['means']))<1e-9,'adaptive means')
    need(np.min(a-f[:,1:,0])>=-1.e-9,'fixed dual lower compared with arbitrary phase')
    panels=[]
    for j,size in enumerate(adaptive['sizes']):
        column=-1 if db==20 else j
        values=[fixed['means'][0],fixed['means'][j+1]]+[adaptive['means'][j]]*3
        suite={k:delta(u,curve[column],source['four_pixel_increment'])
               for k,u,curve in zip(FIVE,values,source['values'],strict=True)}
        panels.append(dict(elements=size,methods=suite))
    return panels


def summarize_all(records,rows,h4,h8,resolved):
    tables=records['tables'];refs=records['reference']
    out={}
    for db in ('12','20'):
        fixed,adaptive=tables[db]
        r=summarize(int(db),refs,fixed,adaptive)
        out[db]=r
    evidence=[]
    missing=resolved['earlier_failures']
    replacements=dict(zip(missing,resolved['replacements'],strict=True))
    need(len(h4)==len(rows)==1000 and len(h8)==279 and missing==[356,398,403,824],'data ranges')
    for db,values,j in [('20',rows,0),('12',h4,0),('12',h8,1)]:
        fixed,adaptive=tables[db]
        slack=[]
        for i,v in enumerate(values):
            check(v,i)
            if v['status']=='failed':
                need(db=='12'and j==0 and i in replacements,'observed replacement')
                rates=replacements[i]
            else:
                rates=[y[1]for y in v['observations']]
            limits=fixed['limits'][i]
            variable=adaptive['limits'][i][j]
            bound=[variable,variable,sum(limits[0]),sum(limits[j+1]),variable,variable]
            slack.append([y-x for x,y in zip(rates,bound,strict=True)])
        s=np.min(slack,axis=0)
        need(np.min(s)>=-1e-8,'observed result cannot exceed an upper bound')
        evidence.append(dict(db=int(db),size=adaptive['sizes'][j],count=len(slack),minimum_slack=s.tolist()))
    fixed,adaptive=tables['20']
    m=refs['readings']['5']
    quantiles={}
    for i,k in enumerate(FIVE):
        values=sorted(sum(t[i])for t in fixed['limits'])if i<2 else sorted(y[0] for y in adaptive['limits'])
        quantiles[k]=[delta(values[math.ceil(len(values)*p)-1],v,m['four_pixel_increment'])
                      for p,v in zip(m['probabilities'],m['quantiles'][i],strict=True)]
    return dict(figures=out,checks=evidence,figure5=quantiles)


def verify_native(tables,diagnostics):
    for db in ('12','20'):
        fixed,allphase=tables[db]
        r=diagnostics['fixed']['d'+db]
        count=len(fixed['sizes'])
        need(r['count']==1000*count and r['minimum_eigenvalue']>1.e-10,'fixed sample count')
        need(max(r['maximum_errors'])<1.e-9 and len(r['maximum_errors'])==2,'fixed error')
        need(np.max(abs(np.array(r['means'])-fixed['means']))<1e-9,'fixed comparison')
        p=0 if db=='12'else 2
        for j in range(2):
            v=diagnostics['phase']['panels'][p+j]
            need(v['count']==500*(count-1)and 0<v['minimum']<1+1e-8 and 0<=v['errors']<1e-8,'native check')
            t=np.mean(allphase['limits'][500*j:500*(j+1)],axis=0)
            need(np.max(abs(t-v['means']))<1e-8,'native phase mean')
    need(len(diagnostics['phase']['panels'])==4,'complete verification')


def verify(rebuild=False,export=None):
    from instant import read_batch
    root=HERE
    ref=read(root/'reference.json')
    data=read(root/'bounds.json')
    life=dict(reference=ref,tables=data['tables'])
    r=summarize_all(life,load_rows(),read_batch(4000),read_batch(8000),read(NINE/'completed.json'))
    need(r==data['report'],'coverage and margins')
    verify_native(data['tables'],data['matlab'])
    if rebuild:
        starts=read(root/'pcg64.json')
        for cfg in [read(root/'configuration.json'),read(NINE/'setup.json')]:
            db=str(cfg['reported']['kappa_satellite_db'])
            strong(cfg,starts,*data['tables'][db],export)
    return r


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rebuild',action='store_true',help='Regenerate from all full PCG64 state vectors')
    p.add_argument('--mat',type=Path,help='Create a new folder of MATLAB verification tapes')
    args=p.parse_args()
    if args.mat:
        args.mat.mkdir(exist_ok=False)
    result=verify(args.rebuild or args.mat is not None,args.mat)
    for db,suite in result['figures'].items():
        for z in suite:
            print(db,z['elements'],[round(z['methods'][k]['ceiling'],5) for k in FIVE])
