"""Sensitivity of E2 to omitted linear constraints and a nonzero sign guard.

Keep the saved linear objective, beam center and control. Add every box,
ray and overlap constraint that may restrict a step of radius 1e-4.
Then restore the b=0 guard at the *linearized* endpoint. None of these
problems changes the actual selected design.
"""
import argparse
from collections import defaultdict
from decimal import Decimal,localcontext
from pathlib import Path

import numpy as np

from angle_inputs import HERE,controls,csv_rows,read,require,precise,check_signs
from angle_review import table,encode
from field_check import basis,panel,receiver
from linear_check import (RADIUS,RAD,LEVEL,model,rational,exact_arrays,upper,lower,
                          proposals,heuristics,inside)

LABEL = 'linear_bound'
GAMMA = 1.e-9
AT = ('all','band','refined')


def reachable(normal,b):
    """A redundant row cannot be violated anywhere in the ball."""
    return rational(b)**2 < RAD**2*sum(rational(t)**2 for t in normal if t)


def extra_rows(packet,center,base):
    v,cfg = packet['angles'],packet['cfg']
    limits = np.asarray(center['limits'])
    free = np.flatnonzero(limits>0.)
    n = len(base['g'])
    m = n-len(free)
    raw = [panel(packet,j) for j in range(1+int(cfg[7]>=0))]
    rows = []
    def add(label,b,vector):
        rows.append([list(label),float(b),[[int(i),float(vector[i])] for i in np.flatnonzero(vector)]])
    for h,i in enumerate(free):
        gap = limits[i]-abs(v[i])
        name = ('box',1+int(i//3),1+int(i%3))
        # The opposite wall is further than the step radius in every case.
        require(limits[i]>RADIUS,'nondegenerate released angle')
        if gap<=RADIUS and name not in base['labels']:
            u = np.zeros(n)
            u[m+h] = np.sign(v[i])
            add(name,gap,u)
    for j,data in enumerate(raw):
        if not limits[j*3]:
            continue
        a = j*3
        k = m+int(np.sum(free<a))
        _,_,face,slopes = basis(v[a:a+3])
        # Columns of dn/d(x,y,z) are orthogonal, with lengths
        # |cos(y)|, 1 and 0. A unit direction therefore has slope <=1.
        for i,ray in enumerate(data[0]):
            c = float(ray@face)
            gap = abs(c)
            name = ('ray',j+1,i+1)
            band = GAMMA if cfg[3]==0 else 0.
            if name in base['labels'] or gap>RADIUS+band+1.e-12:
                continue
            require(gap>2.e-6,'unchanged near-ray membership')
            u = np.zeros(n)
            u[k:k+3] = -np.sign(c)*np.array([ray@dn for _,_,dn in slopes])
            if reachable(u,gap-band):
                add(name,gap,u)
    name = ('floor',0,0)
    if name not in base['labels']:
        signs = {(int(j),int(t)):d>0. for j,t,d in check_signs(packet['sample'],cfg,v)}
        t = receiver(packet,raw,v,signs)['targetGradient']
        u = -np.r_[t[:-6],t[-6+free]]
        gap = center['overlap']-1.e-14
        if reachable(u,gap):
            add(name,gap,u)
    return rows


def extended(base,extra):
    labels = base['labels'].copy()
    D = [a.copy() for a in base['D'].T]
    b = list(base['b'])
    for key,gap,sparse in extra:
        name = tuple(key)
        require(name not in labels and gap>=0.,'new row identity and offset')
        u = np.zeros(len(base['g']))
        for i,v in sparse:
            u[i] = v
        labels.append(name)
        D.append(u)
        b.append(gap)
    D = np.column_stack(D)
    lengths = np.linalg.norm(D,axis=0)
    return dict(g=base['g'],D=D,b=np.asarray(b),labels=labels,lengths=lengths,M=D/lengths)


def guard_variants(packet,full):
    """Use high precision only for the most sensitive b=0 distance rows.

    This is a sensitivity calculation. The objective and normals are not
    recalculated in arbitrary precision.
    """
    b = full['b'].copy()
    refined = b.copy()
    changes = []
    fail = False
    if packet['cfg'][3]==0:
        for j,(kind,index,column) in enumerate(full['labels']):
            if kind!='ray':
                continue
            b[j] -= GAMMA
            require(b[j]>0.,'strict b=0 center')
            refined[j] = b[j]
            if b[j]>1.e-12:
                continue
            args = (packet['sample'],int(packet['cfg'][2]),index-1,column-1,
                    packet['angles'][3*index-3:3*index])
            x = precise(*args,44)
            y = precise(*args,66)
            require(abs(x-y)<Decimal('1e-39'),'consistent cosine')
            with localcontext() as ctx:
                ctx.prec = 64
                distance = float(abs(y)-Decimal('1e-9'))
            fail |= distance<=0.
            changes.append([j,distance])
            refined[j] = distance
    return b,None if fail else refined,changes


def pair(arrays,price,u):
    lo = lower(arrays,u)
    hi = upper(arrays,price)
    require(lo is not None and 0.<=lo<=hi,'certified linear witnesses')
    return lo,hi


def tighten(a,arrays,price,u):
    """Reuse any still-feasible witness. Otherwise produce a new face pair."""
    lo = lower(arrays,u)
    hi = upper(arrays,price)
    if lo is not None and hi-lo<1.e-13:
        return price,u
    baseline = heuristics(a)
    cand,directions = proposals(a,baseline)
    p = min((cand,baseline['prices'],price),key=lambda z:upper(arrays,z))
    val,v = inside(a,arrays,directions)
    if lo is not None and lo>=val:
        v = u
    return p,v


def verify_extra(expected,reported):
    for a,b in zip(expected,reported,strict=True):
        require(a[0]==b[0] and abs(a[1]-b[1])<1.e-14,'additional row and distance')
        for (i,x),(j,y) in zip(a[2],b[2],strict=True):
            require(i==j and abs(x-y)<1.e-8,'additional normal')


def row_data(packet,q,previous,prices,record=None):
    a = model(q,2)
    extra = extra_rows(packet,q,a)
    n = int(q['number'])
    if record is not None:
        require(n==record['number'],'saved model identity')
        verify_extra(extra,record['new'])
        extra = record['new']
    extended_model = extended(a,extra)
    band,refined,changes = guard_variants(packet,extended_model)
    proof = dict(number=n,new=extra,refined=changes,witness={})
    row = {k:previous[k] for k in ('number','stage','id','seed')}
    row.update(b=int(packet['cfg'][3]),added_box=0,added_ray=0,added_floor=0,
               adjusted=len(changes),inadmissible=int(refined is None))
    for key,_,_ in extra:
        row['added_'+key[0]] += 1
    p = np.array([float(t['new_price']) for t in prices])
    u = np.asarray(q['directions'][LABEL])
    lo,hi = pair(exact_arrays(a),p,u)
    require(lo==float(previous['lower']) and hi==float(previous['upper']),'original proof')
    row.update(base_lower=lo,base_upper=hi)
    p = np.r_[p,np.zeros(len(extra))]
    for mode,b in zip(AT,(extended_model['b'],band,refined),strict=True):
        if b is None:
            continue
        system = dict(extended_model,b=b,h=b/extended_model['lengths'])
        arrays = exact_arrays(system)
        if record is None:
            x,y = tighten(system,arrays,p,u)
            witness = [] if np.array_equal(x,p) and np.array_equal(y,u) else [x,y]
        else:
            witness = record['witness'][mode]
        if witness:
            p,u = map(np.asarray,witness)
        proof['witness'][mode] = witness
        require(len(u)==len(a['g']) and len(p)==len(b),'certificate shape')
        low,high = pair(arrays,p,u)
        if mode in ('all','band'):
            require(high<=hi,'nested upper bounds')
        row[mode+'_lower'] = low
        row[mode+'_upper'] = high
        row[mode+'_status'] = 'below' if high<LEVEL else 'above' if low>=LEVEL else 'open'
        lo,hi = low,high
    if record is not None:
        require(record['refined']==changes and set(record['witness'])==set(proof['witness']),'model variants')
    return row,proof


def report(rows):
    by_stage = {}
    for tag in ('start','local','box','local_with_box'):
        if tag=='local_with_box':
            group = list({(r['id'],r['seed']):r for r in rows if r['stage']!='start'}.values())
        else:
            group = [r for r in rows if r['stage']==tag]
        meta = dict(centers=len(group),base_below=sum(r['base_upper']<LEVEL for r in group))
        for k in ('added_box','added_ray','added_floor','adjusted','inadmissible'):
            meta[k] = sum(r[k] for r in group)
        for s in AT:
            use = [q for q in group if s+'_lower' in q]
            meta[s] = dict(rows=len(use),below=sum(q[s+'_status']=='below' for q in use),
                           above=sum(q[s+'_status']=='above' for q in use),
                           undecided=sum(q[s+'_status']=='open' for q in use),
                           max_width=max(q[s+'_upper']-q[s+'_lower'] for q in use),
                           maximum_upper=max(q[s+'_upper'] for q in use))
        for v,w in (('base','all'),('all','band')):
            lo = [r[v+'_lower']-r[w+'_upper'] for r in group]
            hi = [r[v+'_upper']-r[w+'_lower'] for r in group]
            tag0 = v+'_to_'+w
            meta[tag0] = dict(largest_saving_bracket=[max(0.,max(lo)),max(hi)],
                              definite_changes_over_1e_10=sum(t>1.e-10 for t in lo),
                              drops_below=sum(r[v+'_lower']>=LEVEL and r[w+'_upper']<LEVEL for r in group))
        by_stage[tag] = meta
    return by_stage


def process(folder,generate=False):
    records = [read(HERE/f'proof-{j}.json') for j in range(1,5)]
    previous = {int(d['number']):d for d in csv_rows(HERE/'linear.csv') if d['model']==LABEL}
    prices = defaultdict(list)
    for t in csv_rows(HERE/'prices.csv'):
        if t['model']==LABEL:
            prices[int(t['number'])].append(t)
    items = controls()
    rows = []
    out = {}
    for j,block in enumerate(records,1):
        source = f'guard-{j}.json'
        material = [None]*len(block) if generate else read(folder/source)
        data = []
        for q,saved in zip(block,material,strict=True):
            packet,_,_ = next(items)
            n = packet['number']
            require(n==q['number'] and (generate or saved is not None),'covered controls')
            a,t = row_data(packet,q,previous[n],prices[n],saved)
            rows.append(a)
            data.append(t)
        out[source] = encode(data)
    require(len(rows)==140,'input and both local stages')
    summary = report(rows)
    out['guard.csv'] = table(rows)
    out['guard.json'] = encode(summary)
    if generate:
        folder.mkdir(parents=True,exist_ok=False)
        for name,data in out.items():
            with (folder/name).open('xb') as f:
                f.write(data)
    else:
        for name,data in out.items():
            require((folder/name).read_bytes()==data,'recomputed '+name)
    return summary


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--new',type=Path,help='emit an independent set of witnesses in an unused directory')
    cli.add_argument('--check',type=Path,default=HERE,help='verify the supplied witnesses')
    args = cli.parse_args()
    print(process(args.new or args.check,args.new is not None))
