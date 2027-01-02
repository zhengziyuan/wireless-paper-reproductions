"""Compare array placement at identical instantaneous transmit policies.

These are additional controls for Figs. 5–8 and 11–12. No position is
chosen from any of the 500 fast observations. The two slow designs can
differ between MRT and ZF, as in the main experiment.
"""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import sys

import numpy as np

DATA=Path(__file__).resolve().parent
sys.path.insert(0,str(DATA.parent))
from channels import HERE,require,channel,load_bank,lattice,population
from contacts import final_selection
from metrics import interval
from plan import axes
from recheck import direct,scalar_rates
from fast_fixed import suite
from power_challenge import data,newton,polish,TOL
from qtransform import legacy_mrt
from user_policy import read,replay,clustered,evaluate,settings
from loading_controls import selected

FIGURES=(5,6,7,8,11,12)
NAMES=('fixed','mobile')
MODES=('MRT','ZF')


def panels():
    for f in FIGURES:
        for n,line in axes(f).items():
            for x,key in line:yield f,n,x,key


def unique():
    keys=list(dict.fromkeys(key for _,_,_,key in panels()))
    require(len(keys)==61,'distinct fast settings')
    return keys


def missing():
    return [k for k in unique()if k not in settings()]


def paired(key,bank,root,independent):
    r=read(root,'results/'+key)
    t=read(root,'refined/'+key)
    cfg=r['setup']
    require(key==r['key']==t['key'] and cfg==t['setup'],'input')
    n,m,k,p=(cfg[v] for v in ('n','m','kappa','power'))
    u,b,z=population(bank,n,m,range(50))
    build=direct if independent else channel

    def fields(pos):
        return build(pos,u,b,z,k).reshape(500,n,m)
    out={'fixed':fields(lattice(n,.5)[None])}
    actual={}
    replacements=final_selection(root)
    for mode in MODES:
        a=np.asarray(t[mode]['positions'])
        actual[mode]=np.array(t[mode]['mean'])
        for j,item in replacements.get((key,mode),{}).items():
            a[j]=item['variable']
            actual[mode][j]=item['rate']
        d=np.linalg.norm(a[:,:,None]-a[:,None,:],axis=3)+np.eye(n)
        require(d.min()>=.5-1.e-7 and (abs(a)-[n/2,2]).max()<1.e-7,'spacing and walls')
        out[mode]=fields(a)
    return r,p,out,actual


def continue_power(h,x):
    value,gap=replay(h,x)
    changes=[]
    for i in np.flatnonzero(gap>TOL):
        _,c,d=data(h[i:i+1])
        w,it,ok=newton(c[0],d[0],x[i])
        other=code=last=0
        if not ok:
            w,other,code=polish(c[0],d[0],w)
            w,last,ok=newton(c[0],d[0],w)
        r,g=replay(h[i:i+1],w[None])
        require(g[0]<=TOL and r[0]>=value[i]-1.e-9,'fast power tolerance')
        changes.append(dict(id=int(i),power=w.tolist(),old=float(value[i]),gap=float(gap[i]),
                  new=float(r[0]),final=float(g[0]),first=it,steps=other,status=code,last=last))
    return changes


def solve(key,bank,root=HERE):
    """Complete the power/factor grid. The user panels have their own archive."""
    require(key in missing(),'already present in loading/')
    r,p,fields,_=paired(key,bank,root,False)
    result=dict(key=key)
    for side,tag in zip(NAMES,('fixed','MRT'),strict=True):
        h=fields[tag]
        if side=='fixed':
            a=np.array(r['qt']['power'])
            log=r['qt']['log']
        else:
            _,_,a,log=legacy_mrt(h,p)
        w,ref,search=suite(h,p,'mrt')
        # Store fractions of transmit power, including when P differs from 1 W.
        a=a/p
        x=(abs(w)**2).sum(axis=1)/p
        hs=h*np.sqrt(p)
        va=evaluate(hs,a)
        vx=evaluate(hs,x)
        require(max(abs(ref-vx))<1.e-7,'physical MRT rates')
        where=vx>=va
        y=np.where(where[:,None],x,a)
        changes=continue_power(hs,y)
        result[side]=dict(amplitude=a.tolist(),support=x.tolist(),selected=where.astype(int).tolist(),
                amplitude_search=log,power_search=search,changes=changes)
    return result


def retrieve(key,root=HERE,folder=DATA):
    if key not in settings():
        return read(folder,'powers/'+key)
    out=read(root,'loading/'+key)
    for side in NAMES:
        out[side]['changes']=[dict(id=v['slot'],power=v['power'],old=v['old'],
            gap=v['initial_gap'],new=v['new'],final=v['gap'])
            for v in read(root,'loading-repairs')if v['key']==key and v['location']==side]
    return out


def mrt(h,entry):
    """Verify both feasible candidates, the choice, and all refinements."""
    first,extra=[np.array(entry[k])for k in ('amplitude','support')]
    ids=np.array(entry['selected'])
    require(first.shape==extra.shape==(500,h.shape[-1]) and ids.shape==(500,) and
            np.isin(ids,[0,1]).all(),'fast inputs')
    a=evaluate(h,first)
    x=evaluate(h,extra)
    chosen=selected(entry)
    y,gap=replay(h,chosen)
    require(max(abs(y-np.maximum(a,x)))<1.e-7,'selected by coherent field')
    m=clustered(y)
    for j,v in zip(np.flatnonzero(gap>TOL),entry['changes'],strict=True):
        require(v['id']==j and abs(v['gap']-gap[j])<1.e-7 and abs(v['old']-y[j])<1.e-7,
                'all and only the missed tests')
        chosen[j]=v['power']
    r,g=replay(h,chosen)
    require(max(abs(evaluate(h,chosen)-r))<1.e-7 and g.max()<=TOL and
            abs(chosen.sum(axis=1)-1.).max()<1.e-8 and min(r-y)>-1.e-8,'final power shares')
    for v in entry['changes']:
        j=v['id']
        require(max(abs(v['new']-r[j]),abs(v['final']-g[j]))<1.e-7,'continuation')
    return r,m,float(g.max())


def verify(q,bank,root=HERE):
    key=q['key']
    raw,p,fields,moved=paired(key,bank,root,True)
    cfg=raw['setup']
    results={}
    meta=dict(key=key,n=cfg['n'],m=cfg['m'],kappa=cfg['kappa'],power=p)
    for side in NAMES:
        fixed=side=='fixed'
        h=fields['fixed'if fixed else 'MRT']
        z=fields['fixed'if fixed else 'ZF']
        r,m,g=mrt(h*np.sqrt(p),q[side])
        simple=scalar_rates(h,p)['MRT']
        nulled=scalar_rates(z,p)
        if fixed:
            reference=raw['fixed']['mean']
            require(max(abs(clustered(nulled['water'])-reference['ZF']))<1.e-7,'observed fixed ZF')
            if key in settings():
                strong=read(root,'loading/'+key)['fixed']['mean']
            else:
                strong=read(root,'retained/'+key)['MRT']['mean']
            require(max(abs(m-strong))<1.e-7,'fixed reference')
        else:
            require(max(abs(clustered(simple)-moved['MRT']))<1.e-7 and
                    max(abs(clustered(nulled['ZF'])-moved['ZF']))<1.e-7,'same slow solutions')
        require(min(r-simple)>=-1.e-7 and min(nulled['water']-nulled['ZF'])>=-1.e-7,
                'same policy sanity checks')
        results[side]=dict(proportional=clustered(simple),mrt=clustered(r),
                           equal=clustered(nulled['ZF']),zf=clustered(nulled['water']))
        meta[side+'_gap']=g
        meta[side+'_repairs']=len(q[side]['changes'])
        for k,v in results[side].items():meta[side+'_'+k]=float(np.mean(v))
    layout=[]
    for i in range(50):
        row=dict(key=key,layout=i)
        for side,values in results.items():
            for k,v in values.items():row[side+'_'+k]=v[i]
        layout.append(row)
    moves=[(k,k,k)for k in results['mobile']]
    moves.extend([('mixed_mrt','proportional','mrt'),('mixed_zf','equal','zf')])
    for label,mobile,fixed in moves:
        z=interval(results['mobile'][mobile]-results['fixed'][fixed])
        meta[label]=z['mean']
        meta[label+'_se']=z['se']
    return meta,layout


def pack(data):
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=list(data[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(data)
    return s.getvalue()


def build(root=HERE,folder=DATA):
    bank=load_bank(root)
    rows=[];layouts=[]
    for key in unique():
        q=retrieve(key,root,folder)
        require(q['key']==key,'unique settings')
        z,t=verify(q,bank,root)
        rows.append(z)
        layouts.extend(t)
    return rows,layouts


POLICIES=[
    ('proportional','MRT · proportional','#007362',False),
    ('mrt','MRT · adaptive','#245b9a',False),
    ('equal','ZF · equal power','#b14c30',True),
    ('zf','ZF · water filling','#744995','dotted')
]


def chart(rows,user=False,fresh=False):
    from plots import Frame,lane
    current={row['key']:row for row in rows}
    require(set(current)==set(unique())and len(rows)==len(current),'complete figures')
    subset=FIGURES[4:]if user else FIGURES[:4]
    label='11–12' if user else '5–8'
    title='MA   /   How much does placement contribute?'
    foot='Each point averages 50 layouts × 10 fades. Positions stay fixed within each layout. The CSV gives paired standard errors.'
    if fresh:
        title='MA   /   Placement on independent diffuse channels'
        foot='50 unchanged layouts × 1,000 fresh fades. For each layout, the same diffuse samples drive both arrays in canonical coordinates.'
    frame=Frame(title,
        f'Figs. {label}    ·    Movable minus fixed, bit/s/Hz    ·    Identical instantaneous policies at both locations',
        foot,4)
    frame.legend([(t,c,d)for _,t,c,d in POLICIES])
    panel=0
    for f in subset:
        for n,row in axes(f).items():
            keys=[r[1]for r in row]
            title=f'Fig. {f}   ·   N = {n}'
            x='Rician factor, dB'
            if f in (5,6,11,12):
                title+=f"   ·   κ = {current[keys[0]]['kappa']}"
                x='Power, dBm'if f<7 else 'Users'
            ticks=[a for a,_ in row]
            series=[lane([(a,current[k][name])for a,k in row],c,d)
                    for name,_,c,d in POLICIES]
            v=[0.]+[current[k][name]for k in keys for name,_,_,_ in POLICIES]
            step=next(s for s in (.1,.2,.5,1,2,3,4,5,6,8,10,15,20)
                      if math.ceil(max(v)/s)-math.floor(min(v)/s)<=7)
            axis=[step*j for j in range(math.floor(min(v)/step),math.ceil(max(v)/step)+1)]
            frame.panel(panel,title,x,series,ticks,axis)
            panel+=1
    require(panel==4,'four panes')
    return frame.close()


def products(root=HERE,folder=DATA):
    results,per_layout=build(root,folder)
    raw={r['key']:r for r in results}
    index=pack([dict(figure=f,panel=n,x=x,**raw[key])for f,n,x,key in panels()])
    return {'contrasts.csv':index,'per-layout.csv':pack(per_layout),
            'power.svg':chart(results),'users.svg':chart(results,True)}


def validate():
    files=products()
    for k,value in files.items():
        s=(DATA/k).read_text('utf8')
        if k.endswith('.csv'):
            for a,b in zip(csv.reader(io.StringIO(value)),csv.reader(io.StringIO(s)),strict=True):
                for u,v in zip(a,b,strict=True):
                    if u!=v:require(abs(float(u)-float(v))<1.e-7,'released results')
        else:
            require(s==value,'paired placement plots')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',choices=missing(),help='Re-optimize a setting outside the user panels')
    p.add_argument('--output',type=Path,help='Optional file for the new setting')
    args=p.parse_args()
    if args.case:
        bank=load_bank()
        record=solve(args.case,bank)
        print(verify(record,bank)[0])
        if args.output:
            with args.output.open('x',encoding='utf8')as f:json.dump(record,f,allow_nan=False)
    else:
        if args.output:p.error('--output requires --case')
        validate()
        print('Verified 61 settings with matched MRT and ZF, including 24 shared loading settings.')

