"""Separate terminal differences between optimizers from receiver errors."""
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from physics import scenario,channel,mobile
from rayleigh import spatial
from model_curves import close,read,SCHEMES,pages


def flagged(page):
    return [(r['index'],mode) for r in page['rows']for j,mode in enumerate(SCHEMES)
            if max(r['sample_max'][j])>1e-6]


def compare_positions(index,mode,states):
    db=5*(index//100+1)
    sc=scenario(8,5,index%100,10**(db/10))
    tests={}
    names=['python','matlab','scalar']
    assert set(states)==set(names)
    for label in ('iid','corr'):
        rates={}
        for name in names:
            x=np.asarray(states[name])
            assert x.shape==(8,2)
            a=channel(x,sc,spatial(x)[1] if label=='corr'else None)
            y,p,l=mobile(a,1.,mode)
            assert abs(p-1.).max()<1.e-8 and (mode=='MRT'or l.max()<1.e-9)
            rates[name]=(a,y)
        pairs={}
        for u,v in combinations(names,2):
            y,z=rates[u][1],rates[v][1]
            a=abs(y-z);i=int(a.argmax())
            pairs[u+'/'+v]=dict(maximum=float(a[i]),draw=i,cases_above=int((a>1.e-6).sum()),
                       signed_mean=float((y-z).mean()),absolute_mean=float(a.mean()),
                       rates=[float(y[i]),float(z[i])],
                       condition=[float(np.linalg.cond(rates[name][0][i]))for name in (u,v)])
        tests[label]=pairs
    return tests


def motion_gaps(models):
    out={}
    for a,b in combinations(('python','matlab','scalar'),2):
        x=np.asarray(models[a]);y=np.asarray(models[b])
        assert x.shape[1:]==y.shape[1:]==(8,2)
        i=np.arange(max(len(x),len(y)))
        gap=abs(x[np.minimum(i,len(x)-1)]-y[np.minimum(i,len(y)-1)]).max(axis=(1,2))
        j=np.flatnonzero(gap>1.e-8)
        out[a+'/'+b]=dict(peak=float(gap.max()),at=int(gap.argmax()),terminal=float(gap[-1]),
                                first=None if len(j)==0 else int(j[0]))
    return out


def validate(page,summary):
    assert summary['kappa_db']==page['kappa_db']
    assert [(r['index'],r['mode'])for r in summary['examples']]==flagged(page)
    for q in summary['examples']:
        i=q['index']
        known=page['rows'][i%100]
        assert known['index']==i
        m=q['mode'];j=SCHEMES.index(m)
        z=compare_positions(i,m,q['terminals'])
        close(z,q['differences'],1.e-8)
        for c,key in enumerate(('iid','corr')):
            obs=z[key]['python/matlab']
            assert abs(obs['maximum']-known['sample_max'][j][c])<1.e-8
            assert abs(abs(obs['signed_mean'])-known['mean_max'][j][c])<1.e-8
        for a,b in combinations(('python','matlab','scalar'),2):
            terminal=max(abs(np.subtract(q['terminals'][a],q['terminals'][b])).ravel())
            assert abs(q['paths'][a+'/'+b]['terminal']-terminal)<1.e-12
        t=q['scalar_checks']
        assert t['first_stop'] and not t['saved_certificate_violations']
        assert t['max_gap_ratio']<=1 and t['max_primal_ratio']<=1
        assert min(t['min_lower_slack'],t['min_increment'])>=-1.e-6
    return len(summary['examples'])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('require assertions')
    for q in pages(14):
        db=q['kappa_db']
        data=read(HERE/'pair14'/f'differences-{db}.json')
        print(db,'dB, optimizer pairs with terminal sample gap above 1e-6',validate(q,data))
