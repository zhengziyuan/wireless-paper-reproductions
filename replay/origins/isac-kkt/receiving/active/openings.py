"""Choose one restart from the *physical* visibility intervals, b=0.

Only the 2K user rays and 66 illumination directions enter this search.
No discarded direction, utility ordinate, or stored alternative score is used.
"""
import numpy as np
from positions import need
from direct import GUARD, FLOOR, stable, mask
from obstruction import roots, coefficients

OFFSET = 2.e-7
WIDTH = 1.e-13


def samples(u, angle, axis, limit):
    cuts = {-limit, limit}
    for ray in u:
        c = coefficients(ray, angle, axis)
        for level in (-GUARD, GUARD):
            cuts.update(roots(c, level, limit))
    ordered = sorted(cuts)
    points = {-limit, limit}
    narrow = 0
    for a, b in zip(ordered, ordered[1:]):
        width = b-a
        if width <= WIDTH:
            narrow += 1
            continue
        points.add((a+b)/2)
        shift = min(OFFSET, width/4.)
        points.update((a+shift, b-shift))
    return sorted(points), len(ordered)-1, narrow


def propose(x, state):
    need(not x.enabled and not x.b and x.bs.u.shape[1] == 2*x.k+66,
         'physical-path binary mask only')
    w, t, angles = state
    initial = x.channels(angles)
    base = x.metrics(w, x.field(initial,t))['utility']
    signs = mask(initial) > 0.
    proposals = []
    for j, a in enumerate(angles):
        rows = []
        candidate = None
        record = dict(seed=int(x.seed[j]), intervals=0, narrow=0, tested=0, guard=0,
                      weak=0, same=0, crossed=0, selected=0,
                      axis=0, position='', change='', initial_gain='', switches=0)
        for axis in range(2):
            values, count, narrow = samples(x.bs.u[j], a, axis, x.limits[axis])
            record['intervals'] += count
            record['narrow'] += narrow
            rows.extend((axis,v) for v in values)
        for start in range(0,len(rows),256):
            entries = rows[start:start+256]
            n = len(entries)
            r = np.tile(a, (n,1))
            r[np.arange(n),[k for k,_ in entries]] = [v for _,v in entries]
            local = x.subset(np.full(n,j))
            c = local.channels(r)
            ok = stable(local, c)
            d = local.metrics(w[j:j+1], local.field(c, t[j:j+1]))
            good = (d['overlap'] > FLOOR) & (d['inv'] > 0.)
            changed = np.sum((mask(c)>0.) != signs[j], axis=1)
            use = ok & good & (changed>0)
            record['tested'] += n
            record['guard'] += int(np.sum(~ok))
            record['weak'] += int(np.sum(ok & ~good))
            record['same'] += int(np.sum(ok & good & (changed == 0)))
            record['crossed'] += int(np.sum(use))
            if not use.any():
                continue
            ix = int(np.argmax(np.where(use, d['utility'], -np.inf)))
            k, y = entries[ix]
            gain = float(d['utility'][ix]-base[j])
            if candidate is None or gain > record['initial_gain']:
                candidate = r[ix].copy()
                record.update(selected=1, axis=k+1, position=float(y),
                              change=float(y-a[k]), initial_gain=gain,
                              switches=int(changed[ix]))
        need(record['tested'] == sum(record[k] for k in ('guard','weak','same','crossed')),
             'classified interval trials')
        proposals.append((candidate, record))
    return proposals
