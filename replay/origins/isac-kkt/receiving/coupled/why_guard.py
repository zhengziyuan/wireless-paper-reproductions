"""Separate missing linear constraints from the binary visibility guard.

No alternative linear model supplies a candidate control. Every calculation
uses the physical path set, including for settings without a surface.
"""
from pathlib import Path
from argparse import ArgumentParser
import numpy as np

from records import HERE,N,SIZE,packet,require,key,write_new
from actual import Channel
from comparison import bank,joint_data
from report import sensitivity
from test_step import program
from second_pass import inward
from linear_check import (model,LEVEL,heuristics,proposals,exact_arrays,inside,upper)
from angle_review import table,encode


def interval(m):
    a = exact_arrays(m)
    start = heuristics(m)
    p,d = proposals(m,start)
    lo,_ = inside(m,a,d)
    hi = min(upper(a,x) for x in (p,start['prices']))
    if lo<LEVEL<=hi:
        lo2,hi2,_ = inward(m,a)
        lo,hi = max(lo,lo2),min(hi,hi2)
    require(0.<=lo<=hi,'primal-dual interval')
    return lo,hi


def status(lo,hi):
    return 'above' if lo>=LEVEL else ('below' if hi<LEVEL else 'open')


def compute(c,row,changed):
    # Historical E2 row rules on the current gradients and physical paths.
    # Only powers too small for the old overlap cutoff get an overlap row.
    early = model(c.base,2)
    lo,hi = interval(early)
    m = program(c)
    # Keep the exact same matrix, changing only the RHS for visibility.
    mask = np.array([label[0]=='ray' for label in m['labels']])
    b = m['b'] + c.band*mask
    require(np.all(b>=m['b']),'relaxation only')
    protected = (row['out_lo'],row['out_hi']) if changed else (row['updated_lo'],row['updated_hi'])
    if c.band>0. and mask.any():
        low,high = interval(dict(m,b=b,h=b/m['lengths']))
    else:
        low,high = protected
    require(protected[0]<=high,'enlarged model includes protected model')
    return dict(index=int(row['index']),id=c.p['setting'],seed=c.p['seed'],b=int(row['b']),
                source=int(row['source']) if changed else 0,
                early_rows=len(early['labels']),rows=len(m['labels']),rays=int(mask.sum()),
                e2_lo=lo,e2_hi=hi,all_lo=low,all_hi=high,guard_lo=protected[0],guard_hi=protected[1])


def summarize(rows):
    def outcomes(tag):
        return [status(r[tag+'_lo'],r[tag+'_hi']) for r in rows]
    keys = ('e2','all','guard')
    v = {key:outcomes(key) for key in keys}
    def transition(a,b):
        x,y = v[a],v[b]
        gap = [r[a+'_lo']-r[b+'_hi'] for r in rows]
        return dict(over_to_under=sum(p=='above' and q=='below' for p,q in zip(x,y,strict=True)),
                    under_to_over=sum(p=='below' and q=='above' for p,q in zip(x,y,strict=True)),
                    max_lower_difference=max(gap),index=rows[int(np.argmax(gap))]['index'])
    return dict(n=len(rows),b0=sum(r['b']==0 for r in rows),
                classification={k:{s:t.count(s) for s in ('above','below','open')} for k,t in v.items()},
                complete_rows=transition('e2','all'),restore_band=transition('all','guard'))


def run(first=0,stop=N):
    draws,_,_,trials,original,controls = joint_data()
    rows,scores = sensitivity(draws,trials,original)
    controls.update(bank(HERE/'small'))
    changed = {}
    initial = []
    for i in range(first,stop):
        r = rows[i]
        t = key(r)
        p = packet(i)
        initial.append(compute(Channel(p),r,False))
        if t not in controls:
            continue
        z = scores[t]
        w,phase,a = controls[t]
        ref = dict(z,w_residual=z['beam'],phase_residual=z['phase'],rotation_residual=z['ordinary'])
        q = dict(p,w=w,phase=phase,angles=a,ref=ref)
        changed[i] = compute(Channel(q),r,True)
    base = [r for r in initial if r['index']<SIZE]
    neg = [r for r in initial if r['index']>=SIZE]
    main = [changed.get(r['index'],r) if rows[r['index']]['source']!=4 else r for r in base]
    all_rows = [changed.get(r['index'],r) for r in base]
    summary = dict(first=first,stop=stop,extra=len(changed))
    for tag,items in [('before',base),('control',neg),('main',main),('lower',all_rows)]:
        if items:
            summary[tag] = summarize(items)
    values = initial+list(changed.values())
    paths = {f'intervals-{k//2500:02d}.csv':table(values[k:k+2500]) for k in range(0,len(values),2500)}
    paths['summary.json'] = encode(summary)
    return summary,paths


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int,default=N)
    args = parser.parse_args()
    require(0<=args.first<args.stop<=N,'range')
    result,files = run(args.first,args.stop)
    write_new(args.output,files)
    print(encode(result).decode(),end='')
