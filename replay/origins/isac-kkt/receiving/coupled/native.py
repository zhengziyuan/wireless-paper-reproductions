"""Write controls for MATLAB, then check independent returned scores and stops."""
import argparse
from pathlib import Path
import json
from collections import Counter
from math import isfinite
import numpy as np
from scipy.io import loadmat,savemat

from records import (packet,population,HERE,SIZE,N,key,require,pack,csv_rows,ledger,write_new)
from actual import Channel,check_cosine,GAIN,LIMIT,PROBE
from test_step import lift
from linear_check import RADIUS
from comparison import combined,joint_data,bank,close
from angle_review import encode,table


def sources():
    first,_,_,a,b = combined()
    records,_,_,trials,u,v = joint_data()
    changes = {key(t):t for t in trials if t['chosen']}
    extra = bank(HERE/'small')
    sensitivity = {key(t):t for t in trials if key(t) in extra}
    require(extra.keys()==sensitivity.keys(),'lower-threshold bank')
    triples = [(2,a,b),(3,changes,{k:v[k] for k in changes}),(4,sensitivity,extra)]
    refs = {(i,0):r for i,r in enumerate(first)}
    refs.update({(i,1):r for i,r in enumerate(records) if r['admissible']})
    for code,entries,states in triples:
        for k,t in entries.items():
            n = int(t['index'])
            require(key(records[n])==k and k in states,'same pair')
            refs[n,code] = t
    return records,triples,refs


def inclination(c,t):
    r = c.p['angles']
    if not t['admissible']:
        return np.zeros(7)
    a = r.copy()
    d = np.array([t['dx'],t['dy'],0.,t['du'],t['dv'],0.])
    for j in range(len(c.rays)):
        z = slice(3*j,3*j+2)
        if c.limits[z.start]:
            h = d[z]*t['scale']
            a[z] = lift(c,j,h) if t['method']==1 else r[z]+h
    require(np.isfinite(a).all() and np.all(abs(a)<=c.limits) and
            close(np.linalg.norm(a-r),t['distance'],1.e-12),'saved angular trial')
    return np.r_[1.,a]


def exchange(folder):
    """No score or gradient is copied to the MATLAB input."""
    folder.mkdir(exist_ok=False,parents=True)
    records,triples,refs = sources()
    samples = []
    marks = []
    trial = np.empty((N,7))
    corrections = []

    def add(i,code,values):
        a = np.zeros(306)
        a[:4] = [i,code,*population()[i]]
        v = pack(*values)
        a[4:4+len(v)] = v
        samples.append(a)

    for i,t in enumerate(records):
        p = packet(i)
        c = Channel(p)
        add(i,0,(p['w'],p['phase'],p['angles']))
        trial[i] = inclination(c,t)
        for j,k in c.centers:
            value = float(check_cosine(p,j,int(k)))
            marks.append([i,j+1,k+1,value])
            raw = c.base['rays'][j*c.n+k]
            if (value>0.)!=(raw>0.):
                rec = ledger()[population()[i]][1]
                corrections.append(dict(index=i,id=p['setting'],seed=p['seed'],panel=j+1,column=k+1,
                                        native=raw,precise=value,old_rotation=rec['rotation_residual'],
                                        checked_rotation=c.base['rotation'],side=c.base['side']))
    for code,entries,states in triples:
        for k,v in sorted(states.items()):
            add(int(entries[k]['index']),code,v)
    require(len(samples)+int(trial[:,0].sum())==len(refs),'packet coverage')
    for k in range(0,len(samples),1800):
        savemat(folder/f'states-{k//1800:02d}.mat',dict(data=np.asarray(samples[k:k+1800])),
                do_compression=True)
    savemat(folder/'angles.mat',dict(marks=np.asarray(marks,float),trial=trial),do_compression=True)
    with (folder/'contacts.csv').open('xb') as stream:
        stream.write(table(corrections))
    return dict(entries=len(samples),angular_trials=int(trial[:,0].sum()),
                evidence=len(refs),contacts=len(marks),shifted=len(corrections))

def analyse(files,first=0,stop=N):
    rows,_,refs = sources()
    selected = {k:r for k,r in refs.items() if first<=k[0]<stop}
    status = {}
    discrepancies = []
    for file in files:
        obj = loadmat(file,simplify_cells=True)
        names = [str(s).strip() for s in obj['names']]
        require(len(set(names))==len(names) and 'index' in names,'MATLAB output names')
        for line in np.atleast_2d(obj['scores']):
            d = dict(zip(names,map(float,line),strict=True))
            require(all(map(isfinite,d.values())),'finite native data')
            i,h = int(d['index']),int(d['kind'])
            t = selected.pop((i,h))
            require(key(d)==key(t) and (d['index'],d['kind'])==(i,h),'native index and sample')
            g = status.setdefault(str(h),dict(n=0,flips=0,raw_fail=0,unstable=0,
                raw_ordinary=0,native_ordinary=0,clear=0,raw_clear=0,probe_count_changes=0,
                max_utility=0.,max_rate=0.,max_nmse=0.,max_side=0.,max_ordinary=0.,max_margin=0.,
                max_length=0.,max_probe=0.,max_dual=0.,power_error=0.,box=0.,modulus=0.,
                min_overlap=1.e20,min_square=1.e20,min_margin=1.e20))
            g['n'] += 1
            g['flips'] += int(d['raw_flips'])
            g['raw_fail'] += int(not d['raw_stable'])
            g['unstable'] += int(not d['stable'])
            for k in ('overlap','square','margin'):
                g['min_'+k] = min(g['min_'+k],d[k])
            for k in ('box','power_error','modulus'):
                g[k] = max(g[k],d[k])
            g['max_dual'] = max(g['max_dual'],d['dual'])
            g['native_ordinary'] += int(d['ordinary']<=LIMIT)
            g['clear'] += int(d['clear'])
            for k in ('utility','rate','nmse','ordinary','side'):
                ref = t[('trial_' if h==1 else '')+k]
                e = abs(ref-d[k])
                g['max_'+k] = max(g['max_'+k],e)
                if k=='ordinary':
                    g['raw_ordinary'] += int(ref<=LIMIT)
            if h:
                g['max_margin'] = max(g['max_margin'],abs(d['margin']-t['margin']))
                g['max_length'] = max(g['max_length'],abs(d['length']-t['distance' if h==1 else 'length']))
            if h!=1:
                valid = bool(t['side']<=LIMIT and max(t['micro'],t['tick'])<=PROBE)
                g['raw_clear'] += int(valid)
                g['max_probe'] = max(g['max_probe'],abs(t['micro']-d['micro']),abs(t['tick']-d['tick']))
                g['probe_count_changes'] += int(t['valid']!=d['valid'])
            else:
                valid = False
            if (d['raw_flips'] or not d['raw_stable'] or
                bool(d['clear'])!=valid or (h!=1 and t['valid']!=d['valid'])):
                discrepancies.append(dict(index=i,kind=h,id=int(d['id']),seed=int(d['seed']),
                                          flips=int(d['raw_flips']),raw_stable=int(d['raw_stable']),
                                          checked_stable=int(d['stable']),native_clear=int(d['clear']),
                                          python_clear=int(valid),native_count=int(d['valid']),
                                          python_count=int(t['valid']) if h!=1 else 0))
    require(not selected,'native coverage')
    return status,discrepancies


def validate(stats):
    for name,g in stats.items():
        require(g['max_utility']<1.e-7 and g['max_rate']<1.e-7 and g['max_nmse']<1.e-8,
                'native utility reconstruction')
        require(g['max_probe']<1.e-7 and g['max_side']<1.e-6 and g['max_ordinary']<1.e-6 and
                g['native_ordinary']==g['raw_ordinary'],'residual and finite-difference diagnostics')
        require(g['min_overlap']>1.e-14 and g['min_square']>1.e-20 and not g['unstable'] and
                max(g[k] for k in ('power_error','modulus','box','max_length'))<1.e-9 and
                g['max_margin']<1.e-14,'physical checks and step')
        if name!='1':
            require(g['clear']==g['raw_clear']==g['n'],'same-side and two-probe stops')


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument('--export',type=Path)
    mode.add_argument('--read',type=Path,nargs='+')
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--stop',type=int,default=N)
    args = cli.parse_args()
    if args.export:
        print(exchange(args.export))
    else:
        summary,border = analyse(args.read,args.first,args.stop)
        print(json.dumps(summary,indent=2),len(border),'native contact or probe differences')
        validate(summary)
