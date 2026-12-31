"""Full field and residual checks for new designs reused at other settings.

A score comparison at a wider bound or a new weight does not certify
stationarity there. Re-evaluate every such newly adopted physical state.
"""
from pathlib import Path
import csv
import io
import json
import numpy as np
from improve import HERE,BASE,MEASURES,layout,need,core_metrics,check_geometry
from transfer_audit import (read_trials,same,compare,quart,RESIDUAL,BANDS)
from rescan import REPLACED

HEADER=('id','source',*MEASURES)


def load_bank(files):
    from scipy.io import loadmat
    bank={}
    for path in files:
        data=loadmat(path,simplify_cells=True)
        need(tuple(data['keys'])==MEASURES,'after-state columns')
        jobs=data['jobs']
        for item in jobs if isinstance(jobs,list)else [jobs]:
            i=int(item['id'])-3000
            need(i not in bank,'unique after-state batch')
            bank[i]=item
    return bank


def state_map(bank):
    states={}
    points=layout()[0]
    for i,item in bank.items():
        p=points[i]
        need(0<=i<390 and int(item['id'])==3000+i and
             np.array_equal(p.vector(),np.ravel(item['config'])),'target setup')
        values=np.reshape(item['records'],(-1,len(MEASURES)))
        n=len(values)
        w=np.reshape(item['w'],(n,p.m,p.m+p.k))
        t=np.reshape(item['phase'],(n,36))
        a=np.reshape(item['angle'],(n,6))
        for j,x in enumerate(values[:,0]):
            need(x==int(x)and 1<=x<=100 and (i,int(x))not in states,'unique state')
            states[i,int(x)]=(w[j],t[j],a[j])
    return states


def winners(text):
    refs=np.loadtxt(io.StringIO(text),delimiter=',',skiprows=1,dtype=int,ndmin=2)
    need(refs.shape==(390,101)and np.array_equal(refs[:,0],np.arange(390)),'rescan source rows')
    for row in refs:
        i=row[0]
        new=row[1:]-REPLACED
        j=np.flatnonzero((new>=0)&(new!=i))
        if len(j):
            yield int(i),j+1,new[j]


def rows(bank,text):
    points=layout()[0]
    states=state_map(bank)
    for i,seeds,sources in winners(text):
        p=points[i]
        inputs=[]
        for k,j in zip(sources,seeds,strict=True):
            s=points[k]
            need(p.contains(s)and k!=i,'compatible second transfer')
            w,t,r=states[k,j]
            inputs.append((np.sqrt(p.power/s.power)*w,t,r))
        x=p.active(seeds)
        arrays=[np.stack(z)for z in zip(*inputs,strict=True)]
        labels=core_metrics(seeds,x.diagnostics(*arrays))
        check_geometry(labels)
        yield i,dict(id=np.full(len(seeds),i),source=sources,**labels)


def files(bank,text):
    lines=[','.join(HEADER)]
    part=0
    for i,group in rows(bank,text):
        for row in zip(*(group[k]for k in HEADER),strict=True):
            lines.append(','.join(format(float(x),'.17g')for x in row))
        if len(lines)>2500:
            yield f'fields/states-{part:02d}.csv','\n'.join(lines)+'\n'
            lines=[','.join(HEADER)]
            part+=1
    if len(lines)>1:
        yield f'fields/states-{part:02d}.csv','\n'.join(lines)+'\n'


def read(folder=HERE):
    result={}
    for file in sorted((folder/'fields').glob('states-*.csv')):
        with file.open('r',encoding='utf8')as fd:
            reader=csv.reader(fd)
            need(tuple(next(reader))==HEADER,'field columns')
            data=np.array(list(reader),float)
        need(data.shape[1]==len(HEADER)and np.isfinite(data).all(),'physical values')
        for i in np.unique(data[:,0]):
            need(i==int(i)and i not in result,'one block per setting')
            result[int(i)]=dict(zip(HEADER,data[data[:,0]==i].T,strict=True))
    return result


def audit(text,results,trial,signal):
    from rescan import validate as power_check,transfer
    powers=power_check(trial,signal)
    p=layout()[0]
    expected=set()
    n=0
    changed_power=0
    for i,j,k in winners(text):
        y=results[i]
        need(i not in expected and np.array_equal(j,y['seed'])and
             np.array_equal(k,y['source']),'every second transfer exactly once')
        expected.add(i)
        check_geometry(y)
        same(y['utility'],y['rate']-p[i].rho*y['nmse'])
        need(min(y[key].min()for key in RESIDUAL)>=0.,'nonnegative residuals')
        for src in np.unique(k):
            need(p[i].contains(p[src]),'compatible new transfer')
            pos=np.flatnonzero(k==src)
            row=trial[src]
            loc=np.searchsorted(row['seed'],j[pos])
            need(np.array_equal(row['seed'][loc],j[pos]),'same new source seed')
            scale=p[i].power/p[src].power
            rate=row['after_rate']
            if p[i].dbm!=p[src].dbm:
                rate=transfer(powers[src],scale)
                changed_power+=len(pos)
            same(rate[loc],y['rate'][pos])
            same(row['after_nmse'][loc],y['nmse'][pos])
            same(row['after_overlap'][loc]*scale,y['overlap'][pos])
        n+=len(j)
    need(expected==set(results),'physical check coverage')
    if not n:
        return dict(n=0,changed_power=0)
    all_values={k:np.concatenate([q[k]for q in results.values()])for k in MEASURES}
    maximum=np.maximum.reduce([all_values[k]for k in RESIDUAL])
    return dict(n=n,settings=len(results),changed_power=changed_power,maximum_component=quart(maximum),
         thresholds=list(BANDS),all_components_small=[int((maximum<=t).sum())for t in BANDS],
         residuals={k:quart(all_values[k])for k in RESIDUAL},
         feasible={k:float(all_values[k].max())for k in ('power_error','modulus','box')},
         minimum_overlap=float(all_values['overlap'].min()))


def summary(folder=HERE):
    from rescan import load_signals
    text=(folder/'rescan-sources.csv').read_text('utf8')
    stats=audit(text,read(folder),read_trials(folder),load_signals(folder))
    prior=json.loads((folder/'rescan.json').read_bytes())
    need(stats['n']==prior['other_after']and stats['changed_power']==prior['scaled_after'],
         'matched shifted designs')
    return stats


def verify(folder=HERE):
    stats=summary(folder)
    compare(stats,json.loads((folder/'rescan-fields.json').read_bytes()))
    reviews=json.loads((folder/'rescan-native.json').read_bytes())
    need(reviews['count']==stats['n']and reviews['checked']==stats['settings']
         and list(reviews['keys'])==list(MEASURES[1:]),'independent native totals')
    need(max(reviews['peak'][:8])<1.e-8 and max(reviews['peak'][8:])<1.e-6,'native parity')
    check=read(folder)
    seen=set()
    for row in reviews['cases']:
        i=row['id']-4000
        need(i in check and i not in seen and row['n']==len(check[i]['seed']),'native setting')
        seen.add(i)
        same([check[i][k].mean()for k in ('rate','nmse','utility')],row['means'])
    need(seen==set(check),'native coverage')
    return stats['n']


if __name__=='__main__':
    print(verify(),'received new designs at another setting')
