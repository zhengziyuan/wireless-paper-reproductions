"""Evaluate fixed slow designs on independent diffuse fading.

Left-unitary invariance permits a common representation of each line-of-
sight field. The distribution of each design is unchanged. The coupling
changes; no finite archived observation is rotated or overwritten.
"""
import sys
import json
import argparse
from pathlib import Path
import numpy as np
from scipy.io import savemat

FOLDER=Path(__file__).resolve().parent
ROOT=FOLDER.parent
sys.path[:0]=[str(ROOT),str(ROOT/'controls')]
from matched_fast import (require,read,unique,load_bank,population,lattice,final_selection,
       legacy_mrt,suite,scalar_rates,evaluate,replay,TOL,continue_power)
from channels import steering

COUNT=1000
MODES=('fixed','MRT','ZF')
STYLES=('proportional','adaptive','equal','water')
STAT=[f'{kind}_{mode}'for kind in ('fixed','mobile')for mode in STYLES]
# Start with the two low-K sweeps. Every control is predeclared.
FIRST=tuple(f'k-{n}-{v}'for v in (5,0,10,15,20)for n in (6,4))
ORDER=FIRST+tuple(k for k in unique()if k not in FIRST)


def designs(key,ids,root=ROOT):
    t=read(root,'refined/'+key)
    centers=final_selection(root)
    p=t['setup']
    n=p['n']
    pos=[np.broadcast_to(lattice(n,.5),(len(ids),n,2))]
    for mode in ('MRT','ZF'):
        a=np.asarray(t[mode]['positions'])
        for j,r in centers.get((key,mode),{}).items():
            a[j]=r['variable']
        pos.append(a[ids])
    result=np.stack(pos,axis=1)
    require(np.max(abs(result)-np.array([n/2,2]))<1.e-7,'box')
    separation=np.linalg.norm(result[:,:,:,None]-result[:,:,None,:],axis=-1)
    require((separation+np.eye(n)).min()>=.5-1.e-7,'separation')
    return result,p


def root(L):
    """Move the polar factor into the first M rows, keeping N antennas."""
    n,m=L.shape[-2:]
    U,s,VH=np.linalg.svd(L,full_matrices=True)
    V=VH.conj().swapaxes(-1,-2)
    rotation=np.broadcast_to(np.eye(n,dtype=complex),U.shape).copy()
    rotation[...,:m,:m]=V
    rotation=rotation@U.conj().swapaxes(-1,-2)
    R=np.zeros_like(L)
    R[...,:m,:]=(V*s[...,None,:])@VH
    scale=max(float(np.max(abs(L))),1.)
    error=max(float(np.max(abs(rotation@L-R)))/scale,
              float(np.max(abs(rotation@rotation.conj().swapaxes(-1,-2)-np.eye(n)))))
    require(error<1.e-10,'left unitary map')
    return R,rotation,error


def fresh(key,bank,ids,count=COUNT,root_dir=ROOT):
    pos,p=designs(key,ids,root_dir)
    n,m=p['n'],p['m']
    u,b,z=population(bank,n,m,ids,fresh=count)
    los=steering(pos,u[:,None])*np.sqrt(b[:,None,None,:])
    a,U,e=root(los)
    if m==1:
        # The same channel norm at every site yields exactly the same law.
        require(np.max(abs(a-a[:,0:1]))<1.e-10,'single-user steering')
        a[:,1:]=a[:,0:1]
    k=p['kappa']
    h=(np.sqrt(k)*a[:,:,None]+z[:,None])/np.sqrt(1.+k)
    # Check a direct physical implementation on every layout. At this
    # stage the diffuse vector in antenna coordinates is U^H Z.
    noise=U.conj().swapaxes(-1,-2)@z[:,None,0]
    sample=(np.sqrt(k)*los+noise)/np.sqrt(1.+k)
    require(np.max(abs(U@sample-h[:,:,0]))<1.e-9,'coupled channel')
    return [h[:,j].reshape(-1,n,m)for j in range(3)],p,e


def powered(h,p):
    if h.shape[-1]==1:
        fraction=np.ones((len(h),1))
        return fraction,evaluate(h*np.sqrt(p),fraction),0.,0,0
    _,_,amp,log=legacy_mrt(h,p)
    field,ref,stage=suite(h,p,'mrt')
    trial=(abs(field)**2).sum(axis=1)/p
    a=amp/p
    y=h*np.sqrt(p)
    old=evaluate(y,a)
    val=evaluate(y,trial)
    require(max(abs(val-ref))<1.e-7,'direct rate')
    x=np.where((val>=old)[:,None],trial,a)
    changes=continue_power(y,x)
    for z in changes:x[z['id']]=z['power']
    scores,gap=replay(y,x)
    require(gap.max()<=TOL and min(scores-np.maximum(old,val))>=-1.e-7,'power conditions')
    require(max(abs(evaluate(y,x)-scores))<1.e-7 and max(abs(x.sum(1)-1.))<1.e-9,
            'physical power')
    return x,scores,float(max(gap)),len(changes),log['cap']


def step(key,bank,ids,count=COUNT,root_dir=ROOT):
    fields,params,err=fresh(key,bank,ids,count,root_dir)
    p=params['power']
    rates=[]
    certificates=[];repairs=[];capped=[];sol=[]
    for h,z in [(fields[0],fields[0]),(fields[1],fields[2])]:
        base=scalar_rates(z,p)
        simple=scalar_rates(h,p)['MRT']
        x,v,g,n,c=powered(h,p)
        require(min(v-simple)>=-1.e-7 and min(base['water']-base['ZF'])>=-1.e-7,
                 'unchanged policy comparison')
        rates.extend([simple,v,base['ZF'],base['water']])
        sol.append(x.reshape(len(ids),count,-1))
        certificates.append(g)
        repairs.append(n)
        capped.append(c)
    power=np.stack(sol,axis=2)
    rates=np.array(rates).T.reshape(len(ids),count,len(STAT))
    values=rates.mean(axis=1)
    diff=rates[:,:,4:]-rates[:,:,:4]
    if params['m']==1:require(abs(diff).max()<1.e-10,'zero single-user contrast')
    rec=[]
    for j,i in enumerate(ids):
        rec.append(dict(id=int(i),means=values[j].tolist(),
                 sd=diff[j].std(axis=0,ddof=1).tolist(),
                 example=power[j,0].tolist(),rates=rates[j,0].tolist()))
    return dict(key=key,count=count,rows=rec,unitary=err,gaps=certificates,
             repairs=repairs,capped=capped),power


def scatter(ids):
    # PCG64, one generator per layout, independent of the user count.
    rows=[]
    for i in ids:
        rng=np.random.Generator(np.random.PCG64([241005912,2,int(i)]))
        z=rng.standard_normal((COUNT,2,8,7))
        rows.append((z[:,0]+1j*z[:,1])/np.sqrt(2.))
    return np.array(rows)


def exchange(file,**items):
    with Path(file).open('xb')as g:savemat(g,items)


if __name__=='__main__':
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument('key',choices=ORDER)
    opt.add_argument('output',type=Path)
    opt.add_argument('--first',type=int,default=0)
    opt.add_argument('--last',type=int,default=50)
    opt.add_argument('--mat',action='store_true')
    opt.add_argument('--diffuse',action='store_true')
    q=opt.parse_args()
    require(0<=q.first<q.last<=50,'layout range')
    d=q.output
    d.mkdir(exist_ok=True,parents=True)
    if q.diffuse:
        for i in range(0,50,5):
            ids=np.arange(i,i+5)
            exchange(d/f'noise-{i:02d}.mat',ids=ids,noise=scatter(ids))
    b=load_bank()
    for j in range(q.first,q.last,2):
        ids=np.arange(j,min(q.last,j+2))
        record,weights=step(q.key,b,ids)
        tag=f'{q.key}-{j:02d}'
        with (d/(tag+'.json')).open('x',encoding='utf8')as g:json.dump(record,g,allow_nan=False)
        if q.mat:exchange(d/(tag+'.mat'),key=q.key,ids=ids,weights=weights)
        print(tag,record['gaps'],flush=True)
