"""Second pass on unresolved bounds and material predictions missed by the sweep."""
import math
from fractions import Fraction
from decimal import Decimal
import numpy as np

from records import packet, require, SIZE, N
from actual import Channel, PAD, PROBE, GAIN
from test_step import direction,program,trial_grid,diagnostic
from linear_check import (RADIUS,RAD,rational,exact_arrays,lower,upper,heuristics,
                          proposals,LEVEL)


def inward(a,arrays):
    """Restore exact box equalities first, then scale against rational offsets."""
    guess = heuristics(a)
    prices,possible = proposals(a,guess)
    hi = min(upper(arrays,p) for p in (prices,guess['prices']))
    best = 0.,np.zeros_like(a['g'])
    g,D,b = arrays
    for value,v in possible:
        if value<best[0]-1.e-15:
            break
        u = v.copy()
        # Power has zero slack. Project very slightly into its inner side.
        u -= a['M'][:,0]*(max(a['M'][:,0]@u,0.)+1.e-17)
        for name,d,gap in zip(a['labels'],D,b,strict=True):
            if name[0]=='box' and gap==0.:
                i,t = d[0]
                if t*rational(u[i])>0:
                    u[i] = 0.
        x = [rational(y) for y in u]
        bounds = [Fraction(1)]
        for coeff,z in zip(D,b,strict=True):
            dot = sum(y*x[i] for i,y in coeff)
            if dot>z:
                bounds.append(z/dot)
        scale = min(float(min(bounds)),RADIUS/max(1.e-30,np.linalg.norm(u)))
        for margin in (1.e-11,1.e-9,1.e-7,1.e-5,.001):
            move = u*(scale*(1.-margin))
            low = lower(arrays,move)
            if low is not None:
                if low>best[0]:
                    best = low,move
                break
    require(0.<=best[0]<=hi,'exact inward fallback')
    return best[0],hi,best[1]


def refine_model(c):
    a = program(c)
    arr = exact_arrays(a)
    low,hi,x = inward(a,arr)
    free = np.flatnonzero(c.limits)
    step = np.zeros(6)
    step[free] = x[-len(free):]
    step[2::3] = 0.
    return low,hi,step
def wanted(tests):
    return [int(t['index']) for t in tests[:SIZE] if not t['adopted'] and
            (t['hi']>=GAIN or t['lo']<LEVEL<=t['hi'])]


def second(tests):
    from retouch import refine
    from joint_faces import follow
    history,steps,winners = [],[],{}
    for i in wanted(tests):
        p = packet(i)
        c = Channel(p)
        t = tests[i]
        require(t['before_clear'] and c.precise_clear and i<SIZE,'eligible original endpoint')
        lo,hi = t['lo'],t['hi']
        old = lo<LEVEL<=hi
        record = dict(index=i,id=p['setting'],seed=p['seed'])
        seq = []
        result = None
        extra = {}
        if old:
            lo,hi,d = refine_model(c)
            candidates = trial_grid(c,d)
            extra = dict(dx=d[0],dy=d[1],du=d[3],dv=d[4],
                         probes=len(candidates),gain=candidates[0][0] if candidates else 0.)
            result,seq = refine(c,candidates)
        if result is None and hi>=GAIN:
            for ratio in (.997,.75,.5):
                v,w = follow(c,ratio)
                seq.append(w)
                if w['clear']:
                    result = v
                    break
        if result is not None:
            winners[p['setting'],p['seed']] = tuple(result[k] for k in ('w','phase','angles'))
        steps.extend(dict(record,attempt=j+1,**s) for j,s in enumerate(seq))
        history.append(dict(record,disputed=int(old),previous_low=t['lo'],previous_high=t['hi'],
                            low=lo,high=hi,attempts=len(seq),accepted=int(result is not None),**extra))
    return history,steps,winners


def generate(source):
    from comparison import read_study
    from records import blocks
    from angle_review import table
    tests = read_study(source)[0]
    rows,history,controls = second(tests)
    out = {'second.csv':table(rows),'attempts.csv':table(history)}
    for stem,data in blocks(controls):
        out['accepted/'+stem] = data
    summary = dict(tested=len(rows),inward=sum(r['disputed'] for r in rows),
                   attempts=len(history),accepted=len(controls),
                   undecided=sum(r['low']<LEVEL<=r['high'] for r in rows))
    return summary,out


if __name__=='__main__':
    from argparse import ArgumentParser
    from pathlib import Path
    from records import HERE,write_new
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--source',type=Path,default=HERE)
    options = cli.parse_args()
    stats,files = generate(options.source)
    write_new(options.output,files)
    print(stats)
