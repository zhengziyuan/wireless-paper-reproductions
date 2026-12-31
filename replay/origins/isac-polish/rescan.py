"""Sensitivity check with one more finite comparison after the transfer pass.

Allow each improved design to be a candidate at every compatible target.
This is a separate search budget. There is no recursion, optimization or
cross-channel transfer in this comparison.
"""
from pathlib import Path
import csv
import io
import json
import numpy as np
from improve import HERE,BASE,layout,need,read_grid,MEASURES
from channels import NOISE
from records import transfer
from plan import GROUPS,STANDARD,SWEEP
from transfer_audit import (read_trials,assemble,csv_data,paired,same,
                            estimate,METRICS,compare)
KEYS=('signal_1','signal_2','interference_1','interference_2')
HEADER=('id','seed',*KEYS)
REPLACED=1000


def components(packet):
    """Return per-user signal and noise-free interference from a physical state."""
    i=int(packet['id'])-3000
    point=layout()[0][i]
    need(0<=i<390 and np.array_equal(point.vector(),np.ravel(packet['config'])),'refined target')
    if point.shape!=(2,2) or point.k!=2:
        return None
    scores=np.reshape(packet['records'],(-1,len(MEASURES)))
    ids=scores[:,0].astype(int)
    size=len(ids)
    x=point.active(ids)
    w=np.reshape(packet['w'],(size,4,6))
    t=np.reshape(packet['phase'],(size,36))
    r=np.reshape(packet['angle'],(size,6))
    q=x.metrics(w,x.field(x.channels(r),t))
    for key in ('rate','nmse','utility','overlap'):
        same(q[key],scores[:,MEASURES.index(key)])
    powers=np.column_stack((q['signal'],q['interference']-NOISE))
    need(np.min(powers)>=-1.e-14,'valid power split')
    return i,np.column_stack((ids,np.maximum(0.,powers)))


def read_exchange(paths):
    """MAT files with after-states only, as exported by run_refinement.py."""
    from scipy.io import loadmat
    seen=set()
    out={}
    for p in paths:
        job=loadmat(p,simplify_cells=True)
        need(tuple(job['keys'])==MEASURES,'exchange columns')
        rows=job['jobs']
        for x in rows if isinstance(rows,list)else [rows]:
            i=int(x['id'])-3000
            need(i not in seen,'one packet per destination')
            seen.add(i)
            z=components(x)
            if z:
                out[i]=z[1]
    return out,seen


def signal_files(records):
    """Partition on whole configurations. Store a round-trip text representation."""
    part=0
    lines=[','.join(HEADER)]
    count=0
    for i in sorted(records):
        for row in records[i]:
            lines.append(','.join([str(i),str(int(row[0]))]+[format(x,'.17g')for x in row[1:]]))
        count+=len(records[i])
        if count>=4200:
            yield f'signals/powers-{part:02d}.csv','\n'.join(lines)+'\n'
            part+=1
            lines=[','.join(HEADER)]
            count=0
    if count:
        yield f'signals/powers-{part:02d}.csv','\n'.join(lines)+'\n'


def load_signals(folder=HERE):
    data={}
    for file in sorted((folder/'signals').glob('powers-*.csv')):
        with file.open('r',encoding='utf8')as fd:
            items=csv.reader(fd)
            need(tuple(next(items))==HEADER,'power fields')
            rows=np.array(list(items),float)
        need(np.isfinite(rows).all()and rows.shape[1]==len(HEADER)and
             np.min(rows[:,2:])>=0.,'nonnegative user powers')
        for i in np.unique(rows[:,0]):
            need(i==int(i) and i not in data,'unique signal record')
            data[int(i)]=rows[rows[:,0]==i,1:]
    return data


def validate(trials,powers):
    points=layout()[0]
    required={i for i in trials if points[i].shape==(2,2)and points[i].k==2}
    need(set(powers)==required,'all power-sensitive settings')
    out={}
    for i,z in powers.items():
        y=trials[i]
        need(np.array_equal(z[:,0],y['seed']),'same realization')
        out[i]=dict(zip(KEYS,z[:,1:].T,strict=True))
        same(transfer(out[i],1.),y['after_rate'])
    return out


def choose(trials,powers,old):
    rows=validate(trials,powers)
    points=layout()[0]
    final={}
    calls=0
    rejected=0
    for i,t in enumerate(points[:390]):
        winner=old[i]
        source=winner['source'].copy()
        rate=winner['rate'].copy()
        loss=winner['nmse'].copy()
        value=winner['utility'].copy()
        for j in sorted(trials):
            s=points[j]
            if not t.contains(s):
                continue
            y=trials[j]
            loc=y['seed']-1
            scale=t.power/s.power
            r=y['after_rate']if t.dbm==s.dbm else transfer(rows[j],scale)
            e=y['after_nmse']
            u=r-t.rho*e
            feasible=scale*y['after_overlap']>1.e-14
            take=(u>value[loc])&feasible
            calls+=len(loc)
            rejected+=int((~feasible).sum())
            selected=loc[take]
            source[selected]=j+REPLACED
            rate[selected]=r[take]
            loss[selected]=e[take]
            value[selected]=u[take]
        same(value,rate-t.rho*loss)
        final[i]=dict(source=source,rate=rate,nmse=loss,utility=value)
    return final,calls,rejected


def ordering(data):
    """Count conditional order violations across paired nested comparisons.

    Counts are constraint tests on the same channels. One channel can fail
    more than one comparison, especially in the weight sweep.
    """
    p=layout()[0]
    counts={k:dict(pairs=0,tests=0,failed=0,worst=0.,failed_means=0)
            for k in ('power','angle','both','weight_rate','weight_nmse')}
    def measure(label,v):
        q=counts[label]
        q['pairs']+=1
        q['tests']+=len(v)
        q['failed']+=int((v< -1.e-8).sum())
        q['worst']=max(q['worst'],float(-v.min()))
        q['failed_means']+=int(v.mean()< -1.e-8)
    for i,t in enumerate(p[:390]):
        for j,s in enumerate(p[:390]):
            if i==j or not t.contains(s):
                continue
            if t.rho==s.rho and t.dbm>=s.dbm:
                key='angle' if t.dbm==s.dbm else 'power' if s.contains(t)else 'both'
                measure(key,data[i]['utility']-data[j]['utility'])
            if t.rho>s.rho and t.dbm==s.dbm and s.contains(t):
                for key in ('rate','nmse'):
                    measure('weight_'+key,data[j][key]-data[i][key])
    return counts


def sources(winners):
    out=io.StringIO()
    table=csv.writer(out,lineterminator='\n')
    table.writerow(['id']+[f's{i+1}'for i in range(100)])
    for i,w in winners.items():
        table.writerow([i,*w['source']])
    return out.getvalue()


def gain(v):
    return dict(count=int(v.size),mean=float(v.mean()),strict=int((v>1.e-8).sum()),
                minimum=float(v.min()),maximum=float(v.max()))


def statistics(trials,powers,stages,old):
    points,names=layout()
    results,tries,rejected=choose(trials,powers,old)
    direct={i:z['refined']for i,z in stages.items()}
    orders={k:ordering(a)for k,a in [('inherited',old),('refined',direct),('rescanned',results)]}
    for tag in ('inherited','rescanned'):
        need(not any(v['failed']for v in orders[tag].values()),'consistent finite envelope')
    summaries=[]
    delta=[]
    scaled=0
    other=0
    for i,y in results.items():
        t=points[i]
        sources_after=y['source']>=REPLACED
        shifted=sources_after&(y['source']!=i+REPLACED)
        changed_power=np.array([points[j%REPLACED].dbm!=t.dbm for j in y['source']])
        moved=sources_after&changed_power
        scaled+=int(moved.sum())
        other+=int(shifted.sum())
        a=direct[i]
        d=y['utility']-a['utility']
        need(np.min(d)>=-1.e-8,'preserve local improvement')
        delta.append(d)
        z=dict(id=i,rho=t.rho,after_source=int(sources_after.sum()),
               after_elsewhere=int(shifted.sum()),after_scaled=int(moved.sum()))
        for k in METRICS:
            mean,se=estimate(y[k])
            change,err,higher,lower=paired(y[k]-a[k])
            z.update({k:mean,k+'_se':se,k+'_gain':change,k+'_gain_se':err,
                      k+'_up':higher,k+'_down':lower})
        summaries.append(z)
    axis=[]
    pairs=[]
    for name,(figs,grid) in GROUPS.items():
        if not figs:
            continue
        schemes=SWEEP if name=='range'else STANDARD
        for x in grid:
            first=names[name,x,next(iter(schemes))]
            for label in schemes:
                i=names[name,x,label]
                axis.append(dict(axis=name,coordinate=x,scheme=label,**summaries[i]))
                if i==first or name=='range':
                    continue
                v=dict(axis=name,coordinate=x,scheme=label,id=i,reference=first)
                for key in METRICS:
                    values=paired(results[first][key]-results[i][key])
                    for flag,u in zip(('mean','se','up','down'),values,strict=True):
                        v[key+'_'+flag]=u
                pairs.append(v)
    rho10=np.array([p.rho==10 for p in points[:390]])
    delta=np.stack(delta)
    evidence=dict(orders=orders,comparisons=tries,overlap_rejections=rejected,
        scaled_after=scaled,other_after=other,power_rows=sum(map(len,powers.values())),
        all=gain(delta),rho10=gain(delta[rho10]))
    return {'rescan.json':evidence,'rescan-settings.csv':csv_data(summaries),
            'rescan-axes.csv':csv_data(axis),'rescan-pairs.csv':csv_data(pairs),
            'rescan-sources.csv':sources(results)}


def report(folder=HERE,primary=BASE):
    trials=read_trials(folder)
    values=assemble(trials,primary)
    return statistics(trials,load_signals(folder),values,read_grid(primary)[1])


def verify(folder=HERE,primary=BASE):
    q=report(folder,primary)
    for name,z in q.items():
        file=folder/name
        if name.endswith('.json'):
            compare(z,json.loads(file.read_bytes()))
        elif name=='rescan-sources.csv':
            need(z==file.read_text('utf8'),'witness IDs')
        else:
            actual=csv.reader(file.read_text('utf8').splitlines())
            for a,b in zip(actual,csv.reader(z.splitlines()),strict=True):
                for x,y in zip(a,b,strict=True):
                    if x!=y:
                        same(float(x),float(y),1.e-9)
    return q['rescan.json']


if __name__=='__main__':
    print(verify())
