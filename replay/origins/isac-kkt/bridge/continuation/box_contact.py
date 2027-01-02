"""Final exact-box proposal for unresolved pose and ray intersections."""
import argparse
import json
from pathlib import Path

import numpy as np
from branch_checks import (HERE, CASES, SPANS, need, scene, local, regions, permitted,
                           encode, current, FLOOR)
from continue_bridge import unpack, package, prices, file_name
from decimal_check import utility
from intervene import pin, TIE

# A local adjustment of at most 128 representable floats on a spare angle.
WIDTH = 128
CHECKS = 24


def poses(x,r):
    seen = {tuple(r)}
    for j in np.flatnonzero((x.limits>0.)&(x.limits-abs(r)<1.e-10)):
        for fixed in pin(x,r,j):
            k = j-j%3+(1-j%3)
            for t in range(-WIDTH,WIDTH+1):
                if j%3==2 and t:
                    continue
                q = fixed.copy()
                if t:
                    q[k] += t*abs(np.spacing(q[k]))
                if np.all(abs(q)<=x.limits) and tuple(q) not in seen:
                    seen.add(tuple(q))
                    yield q


def trial(e):
    c = CASES[e['id']]
    x = scene(c,[e['draw']])
    state = w,p,r = unpack(e['rescue'])
    initial = current(x,state)
    need(not initial['passed'],'only unresolved endpoints')
    z = local(x,0,*state)
    free = z['free']
    base = regions(x,x.channels(r[None]))[0]
    candidates = []
    total = 0
    for a in poses(x,r):
        total += 1
        trial_ = (w,p,a)
        if not permitted(x,trial_):
            continue
        signs = regions(x,x.channels(a[None]))[0]
        if ((signs>0)!=(base>0)).any():
            continue
        if not x.b and min(abs(signs))<=1.e-9+5.e-16:
            continue
        forecast = float(z['g'][-int(free.sum()):]@(a-r)[free])
        candidates.append((forecast,trial_))
    before,energy = utility(x,state)
    need(energy>FLOOR,'initial target energy')
    high = before
    best = state
    calls = 0
    for estimate,proposed in sorted(candidates,key=lambda a:-a[0])[:CHECKS]:
        if estimate<=-1.e-12:
            break
        value,A = utility(x,proposed)
        calls += 1
        if value>high and A>FLOOR:
            high = value
            best = proposed
    retained = package(x,best)
    need(retained['utility']>=initial['utility']-TIE,'box comparison')
    return dict(id=e['id'],draw=e['draw'],family=e['family'],examined=total,
                admissible=len(candidates),ties=calls,accepted=int(high>before),
                decimal_gain=str(high-before),baseline=str(before),final=str(high),
                retained=retained,price=prices(x,best))


def finish(records):
    items = []
    for span in SPANS:
        rows = json.loads((records/file_name(span)).read_bytes())
        for e in rows:
            if not e['rescue']['passed']:
                items.append(trial(e))
    return items


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('records',type=Path)
    args = p.parse_args()
    output = args.records/'contacts.json'
    need(not output.exists(),'use a fresh destination')
    rows = finish(args.records)
    with output.open('xb') as stream:
        stream.write(encode(rows).encode('ascii'))
    print('Checked',len(rows),'intersections.')


if __name__=='__main__':
    main()
