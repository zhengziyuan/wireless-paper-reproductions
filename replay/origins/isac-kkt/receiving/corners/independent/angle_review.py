"""Audit the MATLAB exchange and export portable scalar and vector evidence."""
import argparse
import csv
import io
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from angle_inputs import HERE,PARTS,LABELS,controls,check_signs,require
from decimal_check import audit as guard
from linear_check import solution,NAMES,LEVEL


def plain(x):
    if isinstance(x,np.ndarray):
        return x.tolist()
    if isinstance(x,np.generic):
        return x.item()
    raise TypeError(type(x).__name__)


def encode(q):
    return (json.dumps(q,allow_nan=False,default=plain,separators=(',',':'))+'\n').encode('utf8')


def table(rows):
    s = io.StringIO()
    keys = dict.fromkeys(key for row in rows for key in row)
    writer = csv.DictWriter(s,fieldnames=list(keys),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return s.getvalue().encode('utf8')


def tests(q):
    probes = np.asarray(q['probes'],float).reshape(-1,11)
    lines = []
    counts = dict(attempts=0,clipped_zero=0,valid=0,weak=0,unstable=0,crossed=0)
    for r in probes:
        step,axis,delta,moved,stable,signal,valid,other,margin,energy,gain = r
        require(bool(valid)==bool(moved and stable and signal),'probe admission')
        counts['attempts'] += 1
        counts['clipped_zero'] += int(not moved)
        counts['weak'] += int(moved and not signal)
        counts['unstable'] += int(moved and not stable)
        counts['valid'] += int(valid)
        counts['crossed'] += int(valid and other)
        lines.append(dict(test=('micro','tick')[int(step)-1],axis=int(axis),radians=delta,
                          moved=int(moved),stable=int(stable),energy_ok=int(signal),valid=int(valid),
                          switch=int(other),min_abs_cosine=margin,overlap=energy,utility_change=gain))
    for j,name in enumerate(('micro','tick'),1):
        scores = [r[10] for r in probes if r[0]==j and r[6]]
        require(abs(max([0.,*scores])-q[name])<1.e-12,'finite gain')
        counts[name+'_valid'] = len(scores)
        counts[name+'_positive'] = sum(int(g>1.e-6) for g in scores)
    return counts,lines


def prices(q,cfg):
    for a in np.asarray(q['prices']).reshape(-1,9):
        panel,k = int(a[0]),int(a[1])
        yield dict(panel=panel,column=k,cosine_or_wall=a[2],nx=a[3],ny=a[4],nz=a[5],
                   price=a[6],distance=a[7],charge=a[8],
                   unused_bridge=int(cfg[7]<0 and panel==1 and k>2*int(cfg[2])+66))


def signed(packet,q,marks):
    lookup = {(int(x[0]),int(x[1])):x for x in np.asarray(q['edges']).reshape(-1,7)}
    prior = {(int(m['panel']),int(m['column'])):m for m in marks}
    found = set()
    for panel,col,d in check_signs(packet['sample'],packet['cfg'],packet['angles']):
        key = int(panel),int(col)
        edge = lookup[key]
        require(abs(d-edge[2])<4.e-15 and int(edge[3])==(d>0),'independent grazing sign')
        row = dict(panel=key[0],column=key[1],native=edge[2],decimal=d,sign=int(d>0),published='')
        if key in prior:
            found.add(key)
            old = float(prior[key]['numpy'])
            require(abs(old-d)<3.e-15 and abs(float(prior[key]['decimal'])-d)<1.e-30,'archived cosine')
            row['published'] = old
        yield row
    require(found==set(prior),'all stored contact records')


def stage(rows):
    return dict(states=len(rows),ordinary=sum(t['ordinary']<=1.e-5 for t in rows),
                side=sum(t['side']<=1.e-5 for t in rows),clear=sum(t['clear'] for t in rows),
                weak_overlap=sum(t['overlap']<1.e-10 for t in rows),
                no_ris=sum(1-t['ris'] for t in rows),
                positive_probes=sum(max(t['micro'],t['tick'])>1.e-6 for t in rows),
                max_micro=max(t['micro'] for t in rows),max_tick=max(t['tick'] for t in rows),
                max_side=max(t['side'] for t in rows),
                **{k:sum(t[k] for t in rows) for k in ('valid','attempts','clipped_zero','weak','unstable','crossed')})


def bounds(rows):
    out = dict(rows=len(rows),published_below=sum(q['published']<LEVEL for q in rows),
               heuristic_below=sum(q['heuristic']<LEVEL for q in rows),
               certified_below=sum(q['status']=='below' for q in rows),
               certified_at_least=sum(q['status']=='above' for q in rows),
               undecided=sum(q['status']=='open' for q in rows),
               max_width=max(q['width'] for q in rows),
               max_dual_saving=max(q['price_reduction'] for q in rows),
               max_possible_saving=max(q['possible_reduction'] for q in rows),
               max_bound_replay_error=max(abs(q['heuristic']-q['published']) for q in rows))
    if 'normalized_bound' in rows[0]:
        out.update(normalized_below=sum(q['normalized_bound']<LEVEL for q in rows),
                   power_aware_below=sum(q['power_aware_bound']<LEVEL for q in rows),
                   max_power_correction=max(abs(q['power_aware_bound']-q['heuristic']) for q in rows),
                   max_normalization_change=max(abs(q['normalized_bound']-q['heuristic']) for q in rows))
    return out


def build(path):
    data = loadmat(path,simplify_cells=True)['audit']
    require(len(data)==209,'209 stage-specific controls')
    main,probe,multiplier,contact,lines,duals = [],[],[],[],[],[]
    err = dict.fromkeys(LABELS,0.)
    absolute = err.copy()
    linear_error = {}
    mismatches = []
    systems = [[],[],[],[]]
    for (packet,ref,marks),q in zip(controls(),data,strict=True):
        n = packet['number']
        i = packet['part']
        require((q['number'],q['part'],q['id'],q['seed'])==
                (n,i,packet['setting'],packet['seed']),'same destination')
        identity = dict(number=n,stage=PARTS[i],id=q['id'],seed=q['seed'])
        cfg = packet['cfg']
        for k in LABELS:
            value,expected = float(q[k]),float(ref[k])
            require(np.isfinite([value,expected]).all(),'finite diagnostic')
            scale = 1.e-26 if k in ('overlap','inv') else 1.
            err[k] = max(err[k],abs(value-expected)/max(scale,abs(expected),abs(value)))
            absolute[k] = max(absolute[k],abs(value-expected))
        old = (float(ref['ordinary'])<=1.e-5,float(ref['side'])<=1.e-5,
               max(float(ref['micro']),float(ref['tick']))<=1.e-6)
        new = (q['ordinary']<=1.e-5,q['side']<=1.e-5,max(q['micro'],q['tick'])<=1.e-6)
        require(q['clear']==(new[1] and new[2]),'same-side decision')
        if old!=new:
            mismatches.append(n)
        center,relative,count,changes = guard(q,packet)
        a,p = tests(q)
        main.append(dict(**identity,origin=packet['origin'],b=int(cfg[3]),ris=int(cfg[7]>=0),
                         **{k:q[k] for k in LABELS},square=q['square'],clear=int(q['clear']),
                         native_rotation=q['native_rotation'],sign_flips=int(q['flips']),
                         max_vertex_slack=q['largestVertex'],cycle=int(q['cycle']),
                         projection_dual=q['dualError'],projection_orthogonality=q['orthoError'],
                         floor_ratio=center,precision_error=relative,precision_probes=count,
                         precision_changes=changes,
                         **{'derivative_'+str(j+1):x for j,x in enumerate(q['gradient'][-6:])},**a))
        probe.extend(dict(number=n,**r) for r in p)
        multiplier.extend(dict(number=n,**r) for r in prices(q,cfg))
        contact.extend(dict(number=n,**r) for r in signed(packet,q,marks))
        if i>=3:
            continue
        keep = {k:q[k] for k in ('number','angles','limits','gradient','overlap','v','edges')}
        if q['overlap']<1.e-10:
            keep['targetGradient'] = q['targetGradient']
        keep['directions'] = {}
        for step in (range(3) if i==0 else (2,)):
            row,display,direction = solution(q,step,packet)
            name = NAMES[step]
            row['published'] = float(ref[name])
            if step==2:
                for kind in ('box','ray','floor'):
                    require(row[kind+'_normals']==int(ref[kind+'_normals']),'angular normal count')
                for label in ('linear_norm','charge','box_price','ray_price','floor_price'):
                    x,y = float(row[label]),float(ref[label])
                    row['reference_'+label] = y
                    linear_error[label] = max(linear_error.get(label,0.),abs(x-y)/max(1.,abs(x),abs(y)))
            lines.append(dict(**identity,**row))
            duals.extend(dict(number=n,model=name,**s) for s in display)
            keep['directions'][name] = direction
        systems[0 if n<=32 else 1 if n<=63 else 2 if n<=126 else 3].append(keep)
    require(max(err.values())<1.e-6,'reference diagnostics')
    report = dict(stages={s:stage([q for q in main if q['stage']==s]) for s in PARTS},
                  compared=len(main),different_flags=mismatches,scaled_max=err,absolute_max=absolute,
                  projection_dual=max(q['projection_dual'] for q in main),
                  projection_orthogonality=max(q['projection_orthogonality'] for q in main),
                  max_vertex_spread=max(q['max_vertex_slack']-q['slack'] for q in main),
                  cycles=sum(q['cycle'] for q in main),
                  signed_contacts=len(contact),published_contacts=sum(q['published']!='' for q in contact),
                  differing_native_signs=sum((q['native']>0)!=(q['decimal']>0) for q in contact),
                  differing_published_signs=sum((q['published']>0)!=(q['decimal']>0)
                                               for q in contact if q['published']!=''),
                  weak_centers=sum(r['floor_ratio'] is not None for r in main),
                  smallest_center_ratio=min(r['floor_ratio'] for r in main if r['floor_ratio'] is not None),
                  decimal_max_relative_error=max(r['precision_error'] for r in main),
                  precise_probes=sum(r['precision_probes'] for r in main),
                  different_energy_tests=sum(r['precision_changes'] for r in main),
                  unused_bs_bridge_normals=sum(q['unused_bridge'] for q in multiplier),
                  positive_unused_bs_prices=sum(q['unused_bridge'] and q['price']>0. for q in multiplier),
                  max_price_replay=linear_error)
    for label,groups in [('local_with_box',('local','box')),('final_last_update',PARTS[3:]),
                         ('tracked_last',('start',*PARTS[3:]))]:
        latest = {}
        for q in main:
            idx = q['id'],q['seed']
            if q['stage'] in groups and (label!='tracked_last' or q['stage']=='start' or idx in latest):
                latest[idx] = q
        report[label] = stage(list(latest.values()))
    report['linear'] = {s+'_'+k:bounds([r for r in lines if r['stage']==s and r['model']==k])
                        for s in PARTS[:3] for k in (NAMES if s=='start' else NAMES[-1:])}
    full = [q for q in lines if q['stage']=='start' and q['model']==NAMES[-1]]
    report['power'] = dict(normalized=sum(r['power_mode']=='normalized' for r in full),
                           largest_abs_norm_error=max(abs(r['relative_norm_error']) for r in full),
                           largest_positive_slack=max(r['power_slack'] for r in full),
                           largest_normalized_utility_change=max(abs(r['normalized_value_delta']) for r in full))
    files = {'controls.csv':table(main),'probes.csv':table(probe),'multipliers.csv':table(multiplier),
             'contacts.csv':table(contact),'linear.csv':table(lines),'prices.csv':table(duals),
             'summary.json':encode(report)}
    for j,q in enumerate(systems,1):
        files[f'proof-{j}.json'] = encode(q)
    return files


def generate(evidence,folder):
    result = build(evidence)
    folder.mkdir(parents=True,exist_ok=False)
    for name,data in result.items():
        with (folder/name).open('xb') as f:
            f.write(data)
    return result


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('evidence',type=Path)
    cli.add_argument('new_directory',type=Path)
    opt = cli.parse_args()
    files = generate(opt.evidence,opt.new_directory)
    print(files['summary.json'].decode('utf8'))
