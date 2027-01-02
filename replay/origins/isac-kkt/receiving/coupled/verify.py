"""Verify score ledgers, regenerated plots, and a diagnostic sample or all states.

Default: regenerate paired summaries from draw-level records; evaluate a
deterministic subset of physical endpoints and their guarded local problems.
--full: repeat these independent checks on the complete angular extension.
"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import math
import numpy as np

from records import (HERE,SIZE,N,key,require,packet,population,csv_rows,read,METRICS,
                     INDEPENDENT,ledger)
from actual import Channel,GAIN,PROBE,LIMIT,check_cosine
from comparison import combined,joint_data,bank,close
from report import generate,sensitivity
from linear_check import LEVEL,RADIUS
from retouch import scene
from test_step import direction,trial_grid
from second_pass import refine_model
from residuals import again
from native import validate
from angle_review import encode


def close_tree(a,b):
    """Regress all counts exactly and continuous values to absolute 1e-12."""
    if isinstance(a,dict) and isinstance(b,dict):
        return a.keys()==b.keys() and all(close_tree(a[k],b[k]) for k in a)
    if isinstance(a,list) and isinstance(b,list):
        return len(a)==len(b) and all(close_tree(x,y) for x,y in zip(a,b))
    if isinstance(a,float) and isinstance(b,float):
        return math.isfinite(a) and math.isfinite(b) and abs(a-b)<=1.e-12
    return a==b


def evidence(rows,scores,native):
    """Audit optional archived sensitivity tables without regenerating them."""
    from why_guard import summarize
    from comparison import num
    root = HERE/'bounds'
    indexed = [num(t) for f in sorted(root.glob('intervals-*.csv')) for t in csv_rows(f)]
    chosen = [t for t in rows if t['chosen']]
    require(len(indexed)==N+len(chosen),'guard comparison coverage')
    for n,t in enumerate(indexed):
        r = rows[n] if n<N else chosen[n-N]
        lo,hi = ('updated_lo','updated_hi') if n<N else ('out_lo','out_hi')
        require((t['index'],key(t),t['source'])==(r['index'],key(r),0 if n<N else r['source']) and
                t['guard_lo']==r[lo] and t['guard_hi']==r[hi] and t['b']==r['b'],'same center')
        require(all(0.<=t[k+'_lo']<=t[k+'_hi'] for k in ('e2','all','guard')) and
                t['all_hi']>=t['guard_lo'],'valid linear comparisons')
    before = indexed[:SIZE]
    s = {r['index']:r for r in indexed[N:]}
    alternative = [s.get(t['index'],t) for t in before]
    main = [a if a['source']!=4 else b for a,b in zip(alternative,before,strict=True)]
    q = read(root/'summary.json')
    for k,table in (('before',before),('control',indexed[SIZE:N]),('main',main),('lower',alternative)):
        require(close_tree(summarize(table),q[k]),'guard comparison: '+k)
    folder = HERE/'margins'
    for group,n in (('before',N),('after',len(chosen))):
        stats = read(folder/f'{group}-0-{N}.json')
        require(n==stats['states'] and stats['new_peak']<=PROBE and not stats['probe_violations'] and
                not stats['material_changes'],'marginal probe decision')
        f = folder/f'{group}-0-{N}.csv'
        edges = csv_rows(f) if f.is_file() else []
        require(sum(int(t['validity_changes']) for t in edges)==stats['validity_changes'] and
                n-sum(1-int(t['consistent']) for t in edges)==stats['model_agreement'],
                'marginal probe counts')
        for t in edges:
            require(key(t)==key(rows[int(t['index'])]),'marginal index')
    require(sum(t['shift'] for t in rows)==len(csv_rows(HERE/'contacts.csv')) and
            native['0']['probe_count_changes']==sum(t['native_count']!=t['python_count']
                for t in csv_rows(HERE/'native-details.csv') if t['kind']=='0'),
            'native contacts and probe counts')
    from components import summarize as effect
    folder = HERE/'parts'
    parts = [num(t) for f in sorted(folder.glob('parts-*.csv')) for t in csv_rows(f)]
    require(len(parts)==len(chosen),'component coverage')
    by_id = {}
    for z,r in zip(parts,chosen,strict=True):
        score = scores[key(r)]
        require((z['index'],key(z),z['source'])==(r['index'],key(r),r['source']) and
                close(z['utility'],score['gain'],1.e-9) and close(z['step'],score['length'],1.e-12),
                'same control in component tests')
        require(close(z['angles']+z['electronic']+z['interaction'],z['utility'],1.e-12) and
                z['single']>=z['strict']>=z['accepted']>=0. and
                z['moved']>=z['allowed']>=z['padded']>=0,
                'single-axis admission and interaction')
        by_id[int(z['index'])] = z
    q = read(folder/'summary.json')
    for k,tag in (('main',False),('extra',True)):
        require(close_tree(effect([t for t in parts if (t['source']==4)==tag]),q[k]),
                'component counts: '+k)
    return indexed[:N],s,by_id


def witness(root):
    """Recompute, without relying on a named task or an external cache."""
    report,outputs = generate(root)
    for file,blob in outputs.items():
        prior = (root/file).read_bytes()
        if prior==blob:
            continue
        # Allow last-bit variation of standard errors across arithmetic libraries.
        if file.endswith('.csv'):
            import csv,io
            aa = csv.DictReader(io.StringIO(prior.decode()))
            bb = csv.DictReader(io.StringIO(blob.decode()))
            require(aa.fieldnames==bb.fieldnames,'column labels: '+file)
            for v,w in zip(aa,bb,strict=True):
                for k in v:
                    require(v[k]==w[k] or close(v[k],w[k],1.e-12),'table agreement: '+file)
        elif file.endswith('.json'):
            import json
            require(close_tree(json.loads(prior),json.loads(blob)),'summary: '+file)
        else:
            require(False,'plotted geometry differs: '+file)
    return report


def coverage(rows):
    """Uniform stride plus original hard cases, sign changes and every second pass."""
    selected = {*range(0,SIZE,173),*range(SIZE,N,37),N-1}
    selected.update(i for i,r in enumerate(rows) if r['shift'] or r['extended'] or r['source']==3)
    selected.update(population().index(key(t)) for t in csv_rows(INDEPENDENT/'seven.csv'))
    for n in range(1,5):
        selected.update([i for i,t in enumerate(rows) if t['source']==n][::59])
    return sorted(selected)


def physical(c,reference):
    """Independently form the fields using the primary transmit-side code."""
    p = c.p
    x = scene(p)
    y = x.diagnostics(p['w'][None],p['phase'][None],p['angles'][None])
    errors = {}
    for k in METRICS:
        dx = abs(float(y[k][0])-float(reference[k]))
        require(dx<1.e-8,'independent physical score '+k)
        errors[k] = dx
    # This global scene retains disconnected columns in a cache only.
    # Its ordinary derivative contains no such physical term. Decimal near-zero
    # signs can differ at b=2; retain the exact side discrepancy explicitly.
    for k in ('box','power_error','modulus'):
        require(y[k][0]<1.e-9,'reconstructed power and bounds')
    require(y['overlap'][0]>1.e-14 and y['inv'][0]>0.,'nondegenerate transmit-side field')
    b = max(y[k][0] for k in ('precoder','phases','rotation'))
    return errors,b


def compare_proof(c,row,after):
    q,_ = direction(c)
    lo,hi = q['lo'],q['hi']
    if lo<LEVEL<=hi:
        low,high,_ = refine_model(c)
        lo,hi = max(lo,low),min(hi,high)
    r,s = ('out_lo','out_hi') if after else ('updated_lo','updated_hi')
    require(0.<=lo<=hi and (lo>=LEVEL)==(row[r]>=LEVEL) and (hi<LEVEL)==(row[s]<LEVEL),
            'linear classification')
    require(abs(hi-row[s])<1.e-10 and abs(lo-row[r])<2.e-10,'linear value agreement')


def verify(root=HERE,full=False):
    report = witness(root)
    if root==HERE:
        native = read(root/'native.json')
        validate(native)
        require(native['0']['n']==N and native['2']['n']==report['main']['changes'] and
                native['3']['n']==report['joint']['changed'] and
                native['4']['n']==report['sensitivity']['changes']-report['main']['changes'],
                'native population')
    records,_,_,trials,primary,controls = joint_data(root)
    relaxed,all_scores = sensitivity(records,trials,primary,root)
    if root==HERE:
        from components import compare as separate
        from why_guard import compute as bands
        incoming,targets,ablation = evidence(relaxed,all_scores,native)
    band_subset = set(coverage(relaxed)) if root==HERE else set()
    small = bank(root/'small')
    all_states = {**controls,**small}
    old_split = combined(root)
    split_results,split_states = old_split[-2:]
    indices = list(range(N)) if full else coverage(relaxed)
    weak = corrected = superseded = contacts = switched = 0
    component_checks = model_checks = 0
    maximum = {k:0. for k in METRICS}
    for i in indices:
        h = packet(i)
        pair = population()[i]
        row = relaxed[i]
        before = Channel(h)
        require(before.precise_clear and before.base['side']<=LIMIT and
                (before.base['ordinary']>LIMIT)==(i<SIZE),'rechecked initial state')
        micro,tick,nvalid = before.probes(h,before.base)
        require(max(micro,tick)<=PROBE and close(micro,row['micro']) and
                close(tick,row['tick']) and nvalid==row['valid'],'rechecked two-coordinate protocol')
        e,o = physical(before,row)
        for k in e:
            maximum[k] = max(maximum[k],e[k])
        require(close(o,max(float(h['ref'][k+'_residual']) for k in ('w','phase','rotation')),1.e-6),
                'original derivative')
        contacts += before.mask_changes
        switched += int(abs(o-before.base['ordinary'])>1.e-6)
        weak += int(before.A<1.e-10)
        compare_proof(before,row,False)
        if i in band_subset:
            alt = bands(before,row,False)
            require(close_tree(alt,incoming[i]),'alternative linear models')
            model_checks += 1
        d = np.array([row['dx'],row['dy'],0.,row['du'],row['dv'],0.])
        proposals = trial_grid(before,d)
        require(len(proposals)==row['admissible'] and sum(v[1] for v in proposals)==row['normal'] and
                close(proposals[0][0] if proposals else 0.,row['gain'],1.e-8),'actual angular probes')
        if row['chosen']:
            corrected += 1
            q = all_scores[pair]
            end,v = again(h,all_states[pair],q,pair not in small)
            err,res = physical(end,q)
            require(close(res,v['ordinary'],1.e-6) and v['gain']>0.,'changed physical solution')
            for k in err:
                maximum[k] = max(maximum[k],err[k])
            compare_proof(end,row,True)
            if i in band_subset:
                require(close_tree(bands(end,row,True),targets[i]),'after-model comparison')
                model_checks += 1
            if root==HERE:
                part = separate(i,row,q,all_states[pair])
                require(close_tree(part,ablation[i]),'substituted component diagnostics')
                component_checks += 1
            if row['source']==3:
                superseded += 1
                again(h,split_states[pair],split_results[pair])
    return dict(figures=16,indices=len(indices),changed=corrected,earlier=superseded,
                weak=weak,contacts=contacts,ordinary_differences=switched,max_errors=maximum,
                component_checks=component_checks,model_checks=model_checks,
                full=full,charts=len(report['charts']))


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--full',action='store_true')
    cli.add_argument('--root',type=Path,default=HERE)
    a = cli.parse_args()
    print(encode(verify(a.root,a.full)).decode(),end='')
