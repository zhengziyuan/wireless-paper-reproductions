"""Verify the compact angular comparison and all primal/dual certificates.

Reconstruct the fields a second way and check all admissible probe gains.
The rational linear proof treats the supplied MATLAB gradients as data.
No optimizer or stored solver status is used to verify the bounds.
"""
import argparse
from collections import defaultdict
from pathlib import Path
import numpy as np

from angle_inputs import HERE,PARTS,LABELS,controls,csv_rows,read,require
from linear_check import model,exact_arrays,upper,lower,NAMES,LEVEL,power_gap,rational
from field_check import Replay


def near(x,y,tol=1.e-10):
    x,y = float(x),float(y)
    require(np.isfinite([x,y]).all() and abs(x-y)<=tol*max(1.,abs(x),abs(y)),f'{x} versus {y}')


def by_number(path):
    dest = defaultdict(list)
    for row in csv_rows(path):
        dest[int(row['number'])].append(row)
    require(all(1<=i<=209 for i in dest),'stage number')
    return dest


def check_perturbations(r,packet,probes):
    cfg = packet['cfg']
    lim = np.repeat(np.maximum(cfg[6:8],0.),3)*float(np.pi/180.)
    axes = np.flatnonzero(lim>0.)
    ids = [(name,sign*(i+1)) for name in ('micro','tick') for i in axes for sign in (1,-1)]
    require([(p['test'],int(p['axis'])) for p in probes]==ids,'full signed coordinate set')
    counts = dict(attempts=0,clipped_zero=0,valid=0,weak=0,unstable=0,crossed=0)
    peaks = dict(micro=0.,tick=0.)
    for p in probes:
        k = int(p['axis'])
        h = abs(k)-1
        x = packet['angles'][h]
        length = 2.e-7 if p['test']=='micro' else np.pi/18000.
        d = float(np.clip(x+np.sign(k)*length,-lim[h],lim[h])-x)
        near(d,p['radians'],1.e-18)
        valid = bool(int(p['valid']))
        stable = cfg[3]!=0 or float(p['min_abs_cosine'])>1.e-9
        strong = bool(int(p['energy_ok']))
        require(stable==bool(int(p['stable'])) and bool(d)==bool(int(p['moved'])),'actual motion')
        require(valid==bool(d and stable and strong),'admission')
        require(not strong or float(p['overlap'])>1.e-14,'numerical guard')
        counts['attempts'] += 1
        counts['clipped_zero'] += int(not d)
        counts['valid'] += int(valid)
        counts['unstable'] += int(bool(d) and not stable)
        counts['weak'] += int(bool(d) and not strong)
        counts['crossed'] += int(valid and p['switch']=='1')
        if valid:
            peaks[p['test']] = max(peaks[p['test']],float(p['utility_change']))
    require(all(int(r[k])==x for k,x in counts.items()),'probe counts')
    for k,x in peaks.items():
        near(r[k],x,1.e-15)


def check_projection(r,packet,rows):
    g = np.array([float(r['derivative_'+str(j)]) for j in range(1,7)])
    limit = np.repeat(np.maximum(packet['cfg'][6:8],0.),3)*(np.pi/180.)
    a = packet['angles']
    mask = ((a>=limit)&(g>0.))|((a<=-limit)&(g<0.))
    basic = np.where(mask,0.,g)
    near(np.linalg.norm(basic),r['rotation_residual'])
    fitted = np.where(limit==0.,0.,g)
    slack = 0.
    for row in rows:
        j,k = int(row['panel']),int(row['column'])
        u = np.array([float(row[h]) for h in ('nx','ny','nz')])
        p = float(row['price'])
        b = float(row['distance'])
        h = 3*(j-1)
        require(p>=0. and b>=0. and limit[h]>0.,'normal sign and released axes')
        if k<0:
            i = -k-1
            require(abs(a[h+i])>=limit[h+i] and b==0. and
                    np.array_equal(u,np.eye(3)[i]*np.sign(a[h+i])),'wall orientation')
        else:
            require(b==abs(float(row['cosine_or_wall']))<=2.e-6 and u[2]==0.,'ray orientation')
        near(p*b,row['charge'],1.e-15)
        fitted[h:h+3] -= p*u
        slack += p*b
    for row in rows:
        h = 3*(int(row['panel'])-1)
        v = np.array([float(row[k]) for k in ('nx','ny','nz')])
        dot = v@fitted[h:h+3]
        require(dot<=1.e-8*max(1.,np.linalg.norm(g)*np.linalg.norm(v)),'polar inequality')
        require(abs(dot*float(row['price']))<=1.e-8*max(1.,g@g),'complementarity of the projection')
    near(np.linalg.norm(fitted),r['branch'])
    near(slack,r['slack'],1.e-12)
    w,t = float(r['w_residual']),float(r['phase_residual'])
    near(max(w,t,np.linalg.norm(basic)),r['ordinary'])
    near(max(w,t,np.linalg.norm(fitted),slack),r['side'])


def linear(folder,main,records,parameters):
    lines = csv_rows(folder/'linear.csv')
    table = {(int(q['number']),q['model']):q for q in lines}
    prices = defaultdict(list)
    for p in csv_rows(folder/'prices.csv'):
        prices[int(p['number']),p['model']].append(p)
    required = {(i,k) for i in range(1,141) for k in (NAMES if i<=63 else NAMES[-1:])}
    require(len(lines)==266 and set(table)==set(prices)==required,'all price problems')
    for q,r in zip(records,main[:140],strict=True):
        i = int(q['number'])
        near(q['overlap'],r['overlap'],1.e-25)
        require(np.array_equal(q['gradient'][-6:],[float(r['derivative_'+str(j)]) for j in range(1,7)]),
                'angular objective derivatives')
        require(set(q['directions'])==set(NAMES if i<=63 else NAMES[-1:]),'witnesses')
        for tag,step in q['directions'].items():
            job = i,tag
            a = model(q,NAMES.index(tag))
            vectors = exact_arrays(a)
            u = np.asarray(step)
            require(len(u)==len(a['g']) and np.isfinite(u).all(),'primal dimensions')
            row = table[job]
            packet,ref = parameters[i]
            require((int(row['id']),int(row['seed']),row['stage'])==
                    (int(r['id']),int(r['seed']),r['stage']),'bound identities')
            require(float(row['published'])==float(ref[tag]),'archived bound')
            require(int(row['size'])==len(a['g']) and int(row['columns'])==len(a['b']),'bound shape')
            regular = []
            improved = []
            for j,(p,label) in enumerate(zip(prices[job],a['labels'],strict=True)):
                require((p['kind'],int(p['panel']),int(p['index']))==label,'normal identities')
                near(p['slack'],a['b'][j],1.e-25)
                near(p['length'],a['lengths'][j])
                regular.append(float(p['heuristic_price']))
                improved.append(float(p['new_price']))
                near(p['charge'],improved[-1]*a['b'][j],1.e-15)
            lo = lower(vectors,u)
            hi = upper(vectors,improved)
            before = upper(vectors,regular)
            require(lo is not None and 0.<=lo<=hi<=before,'primal/dual bracket')
            require((lo,hi,before)==tuple(float(row[k]) for k in ('lower','upper','heuristic')),
                    'directed rounding of the saved certificates')
            state = 'below' if hi<LEVEL else 'above' if lo>=LEVEL else 'open'
            require(state==row['status'],'classification')
            for key,value in [('width',hi-lo),('price_reduction',before-hi),('possible_reduction',before-lo)]:
                require(float(row[key])==value,key)
            near(np.linalg.norm(a['g']-a['D']@regular),row['linear_norm'],1.e-10)
            near(a['b']@regular,row['charge'],1.e-12)
            for kind in ('box','ray','floor','power'):
                k = [z for z,label in zip(regular,a['labels'],strict=True) if label[0]==kind]
                require(len(k)==int(row[kind+'_normals']),'column totals')
                near(sum(k),row[kind+'_price'])
            if tag==NAMES[-1]:
                for key in ('linear_norm','charge','box_price','ray_price','floor_price'):
                    require(float(row['reference_'+key])==float(ref[key]),'reference prices')
                    near(row[key],ref[key],1.e-6)
            if i<=63:
                delta,slack = power_gap(packet)
                near(delta,row['relative_norm_error'],1.e-28)
                near(max(0.,slack),row['power_slack'],1.e-28)
                actual = (upper(vectors,regular,rational(max(0.,slack))) if delta<=0.
                          else float(row['normalized_bound']))
                require(actual==float(row['power_aware_bound']),'actual power allowance')
    return lines


def verify(folder=HERE):
    report = read(folder/'summary.json')
    main = csv_rows(folder/'controls.csv')
    probes = by_number(folder/'probes.csv')
    multipliers = by_number(folder/'multipliers.csv')
    contacts = csv_rows(folder/'contacts.csv')
    ledger = by_number(folder/'contacts.csv')
    changed = []
    records = [q for j in range(1,5) for q in read(folder/f'proof-{j}.json')]
    require([int(q['number']) for q in records]==list(range(1,141)),'all linearization points')
    parameters = {}
    replay = Replay()
    for (packet,ref,_),r in zip(controls(),main,strict=True):
        i = int(r['number'])
        require((i,int(r['id']),int(r['seed']),r['stage'])==
                (packet['number'],packet['setting'],packet['seed'],PARTS[packet['part']]),'record identity')
        if i<=140:
            parameters[i] = packet,ref
        replay.validate(packet,r,probes[i],multipliers[i],ledger[i],records[i-1] if i<=140 else None)
        check_perturbations(r,packet,probes[i])
        check_projection(r,packet,multipliers[i])
        for k in LABELS:
            if k in ('inv','overlap'):
                x,y = float(r[k]),float(ref[k])
                require(x>0. and abs(1.-x/y)<1.e-6,'relative echo')
            else:
                near(r[k],ref[k],1.e-6)
        clear = float(r['side'])<=1.e-5 and max(float(r['micro']),float(r['tick']))<=1.e-6
        require(int(r['clear'])==clear,'two-probe flag')
        def status(v):
            return (float(v['side'])<=1.e-5,float(v['ordinary'])<=1.e-5,
                    max(float(v['micro']),float(v['tick']))<=1.e-6)
        if status(r)!=status(ref):
            changed.append(i)
    require(len(main)==report['compared']==209 and changed==report['different_flags'],'population')
    require(len(contacts)==report['signed_contacts'] and sum(x['published']!='' for x in contacts)==
            report['published_contacts'],'contact counts')
    for entry in contacts:
        require((float(entry['decimal'])>0.)==bool(int(entry['sign'])),'signed edge')
    lines = linear(folder,main,records,parameters)
    for stage in PARTS:
        section = [r for r in main if r['stage']==stage]
        summary = report['stages'][stage]
        require(summary['states']==len(section) and summary['clear']==sum(int(r['clear']) for r in section),
                'stage totals')
        require(all(summary[key]==sum(float(r[key])<=1.e-5 for r in section)
                    for key in ('ordinary','side')),'stop counts')
    for s,meta in report['linear'].items():
        cases = [r for r in lines if r['stage']+'_'+r['model']==s]
        require(len(cases)==meta['rows'] and sum(r['status']=='below' for r in cases)==meta['certified_below'],
                'certified counts')
        require(sum(r['status']=='above' for r in cases)==meta['certified_at_least'] and
                sum(r['status']=='open' for r in cases)==meta['undecided'],'borderline counts')
        for k in ('published','heuristic','normalized_bound','power_aware_bound'):
            if cases[0][k]:
                require(meta[k.replace('_bound','')+'_below']==sum(float(r[k])<LEVEL for r in cases),
                        'linear threshold counts')
    return dict(states=len(main),probes=sum(len(q) for q in probes.values()),certificates=len(lines),
                changed_flags=changed,contacts=len(contacts),field_replay=replay.result())


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',nargs='?',type=Path,default=HERE)
    print(verify(cli.parse_args().folder))
