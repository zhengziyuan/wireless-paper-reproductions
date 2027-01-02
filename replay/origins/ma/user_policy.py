"""Hold the fixed MRT power rule constant in the power and user panels.

At a slow position the channel changes ten times. Every fast optimization
sees only that realization, including the choice between two legal power
vectors. The supplementary paired comparison applies that rule to both
positions. It does not alter the slow design.
"""
import argparse
import csv
import io
import json
from pathlib import Path
import numpy as np
from channels import HERE,require,channel,load_bank,population,lattice
from plan import axes
from metrics import interval
from recheck import direct
from fast_fixed import suite
from qtransform import legacy_mrt
from contacts import final_selection


def settings():
    return [key for f in (11,12)for line in axes(f).values()for m,key in line]


def read(root,name):
    return json.loads((root/(name+'.json')).read_bytes())


def case(key,bank,root,independent=False):
    r=read(root,'results/'+key)
    cfg=r['setup']
    n,m,k,p=(cfg[v] for v in ('n','m','kappa','power'))
    require(p==1. and key in settings(),'user loading')
    t=read(root,'refined/'+key)['MRT']
    pos=np.array(t['positions'])
    mobile=np.array(t['mean'])
    for i,q in final_selection(root).get((key,'MRT'),{}).items():
        pos[i]=q['variable']
        mobile[i]=q['rate']
    gap=np.linalg.norm(pos[:,:,None]-pos[:,None,:],axis=-1)+np.eye(n)
    require(np.min(gap)>.5-1.e-7 and np.max(abs(pos)-[n/2,2])<1.e-7,'layout')
    u,b,z=population(bank,n,m,range(50))
    response=direct if independent else channel
    def build(s):
        return response(s,u,b,z,k).reshape(500,n,m)
    return r,{'fixed':build(lattice(n,.5)[None,:,:]),'mobile':build(pos)},mobile


def clustered(y):
    return np.asarray(y).reshape(50,10).mean(axis=1)


def evaluate(h,p):
    """Direct coherent and interfering fields for each selected beam."""
    require(np.isfinite(p).all()and min(p.ravel())>=0. and np.max(p.sum(axis=1))<=1.+1.e-9,
            'nonnegative feasible powers')
    w=h*np.sqrt(p/(abs(h)**2).sum(axis=1))[:,None]
    v=abs(h.conj().swapaxes(1,2)@w)**2
    j=np.arange(h.shape[2])
    signal=v[:,j,j].copy()
    v[:,j,j]=0.
    return np.log2(1.+signal/(1.+v.sum(axis=-1))).sum(axis=1)


def solve(key,bank,root=HERE):
    q,fields,_=case(key,bank,root)
    result={'key':key}
    for label,h in fields.items():
        if label=='fixed':
            first=np.asarray(q['qt']['power'])
            stages=q['qt']['log']
        else:
            _,_,first,stages=legacy_mrt(h,1.)
        w,r,history=suite(h,1.,'mrt')
        more=(abs(w)**2).sum(axis=1)
        x=evaluate(h,first)
        y=evaluate(h,more)
        require(max(abs(y-r))<1.e-8,'support candidates')
        use=y>=x
        power=np.where(use[:,None],more,first)
        val=evaluate(h,power)
        require(np.max(abs(val-np.maximum(x,y)))<1.e-8,'per-slot selection')
        result[label]=dict(amplitude=first.tolist(),support=more.tolist(),
               selected=use.astype(int).tolist(),mean=clustered(val).tolist(),
               power_search=history,amplitude_search=stages)
    return result


def replay(h,w):
    """Calculate the rates and all possible power-transfer derivatives."""
    gain=(abs(h)**2).sum(axis=1)
    gram=abs(h.conj().swapaxes(1,2)@h)**2/gain[:,None]
    received=np.einsum('bij,bj->bi',gram,w)+1.
    signal=gain*w
    other=received-signal
    g=(gain/other-np.einsum('bij,bi->bj',gram,signal/(received*other)))/np.log(2.)
    gap=np.max(g,axis=1)-(g*w).sum(axis=1)
    return np.log2(received/other).sum(axis=1),gap


def audit(data,bank,root=HERE):
    key=data['key']
    q,fields,mobile=case(key,bank,root,True)
    v=q['setup']
    rows={}
    for label,h in fields.items():
        out=data[label]
        a,s=[np.asarray(out[z])for z in ('amplitude','support')]
        require(a.shape==s.shape==(500,v['m'])and min(a.min(),s.min())>=0. and
                max(a.sum(axis=1).max(),s.sum(axis=1).max())<=1.+1.e-9,'power budget')
        first,g0=replay(h,a)
        strong,g1=replay(h,s)
        selected=np.asarray(out['selected'])
        require(selected.shape==(500,) and np.isin(selected,[0,1]).all(),'candidate ids')
        best=np.where(selected==1,strong,first)
        gap=np.where(selected==1,g1,g0)
        require(max(abs(np.maximum(first,strong)-best))<1.e-7 and
                max(abs(clustered(best)-out['mean']))<1.e-7,'stronger MRT')
        g=(abs(h)**2).sum(axis=1)
        regular,_=replay(h,g/g.sum(axis=1,keepdims=True))
        shared=mobile if label=='mobile'else q['fixed']['mean']['matched_MRT']
        require(max(abs(clustered(regular)-shared))<1.e-7,'original MRT direction')
        if label=='fixed':
            require(max(abs(clustered(first)-q['qt']['mean']))<1.e-7,'amplitude comparator')
            if key.startswith('p-'):
                old=read(root,'retained/'+key)['MRT']['mean']
                require(max(abs(clustered(best)-old))<1.e-7,'shared power point')
        rows[label]=(clustered(regular),clustered(first),clustered(best),int(sum(gap>1.e-5)),
                     float(max(gap)),int(sum(best>first+1.e-7)),int(sum(best>strong+1.e-7)))
    fixed,ma=rows['fixed'],rows['mobile']
    entry=dict(key=key,kappa=v['kappa'],antennas=v['n'],users=v['m'])
    for z,r in [('fixed',fixed),('mobile',ma)]:
        for policy,values in zip(('shared','qt','selected'),r[:3],strict=True):
            entry[z+'_'+policy]=float(np.mean(values))
        entry[z+'_power_misses']=r[3]
        entry[z+'_max_gap']=r[4]
        entry[z+'_above_qt']=r[5]
        entry[z+'_above_support']=r[6]
    for name,delta in [('shared',ma[0]-fixed[0]),('qt',ma[1]-fixed[1]),('selected',ma[2]-fixed[2]),
                       ('main',ma[0]-fixed[2]),('old',ma[0]-fixed[1])]:
        stat=interval(delta)
        entry[name+'_gap']=stat['mean']
        entry[name+'_se']=stat['se']
    return entry


def summary(root=HERE):
    bank=load_bank(root)
    out=[]
    for key in settings():
        z=read(root,'loading/'+key)
        require(z['key']==key,'setting')
        out.append(audit(z,bank,root))
    b=io.StringIO()
    w=csv.DictWriter(b,fieldnames=list(out[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(out)
    return b.getvalue()


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--case',choices=settings())
    cli.add_argument('--save',type=Path)
    a=cli.parse_args()
    if a.case:
        bank=load_bank()
        result=solve(a.case,bank)
        print(audit(result,bank))
        if a.save:
            with a.save.open('x',encoding='utf8')as fp:json.dump(result,fp,allow_nan=False)
    else:
        sheet=summary()
        require(sheet.encode()==(HERE/'loading.csv').read_bytes(),'matched policy summary')
        print('Checked 24 settings, each with two locations and 500 fast power allocations.')
