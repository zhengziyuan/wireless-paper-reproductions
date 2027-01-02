"""What remains after a local solve at the receiving point?

A finite-radius bound for the first-order model on a single visibility
region. This is an auxiliary diagnostic. It never clears a failed test.
"""
from pathlib import Path
import sys
import argparse
import csv
import math
from collections import Counter
import numpy as np
from scipy.optimize import nnls

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
from scope import (HERE, read, write, diagnostics, load, mask, near, need, stable,
                   TOL, CHANGE, FLOOR, DIST, coordinates)
from second_order import N, local, encode
from horizon import normal, CUT
from overlap import differential, ACTIVE
from retune import pivots
from review_reception import csv_text

RADIUS = 1.e-4


def key(r):
    return int(r['id']), int(r['seed'])


def read_tables(folder, pattern):
    for file in sorted(folder.glob(pattern)):
        with file.open(encoding='utf8') as stream:
            yield from csv.DictReader(stream)


def unresolved():
    """Return the local portion of the 656 unsettled channel decisions."""
    decisions = {key(r): r for r in read_tables(HERE/'exchange', 'changed-*.csv')}
    members = list(read_tables(HERE/'checks', 'pairs-*.csv'))
    need(len(members) == 1831 and len(decisions) == 2416, 'population')
    pairs = []
    for j, r in enumerate(members):
        changed = decisions.get(key(r))
        prior = 'before_'
        if changed is not None:
            if changed['kind'] != 'receiving' or changed['id'] != changed['origin']:
                continue
            prior = 'after_'
            near(float(changed['utility']),float(r['after_utility']),1.e-10)
        if int(r[prior+'clear']) == 0:
            pairs.append((j,r,prior))
    need(len(pairs) == len(set(key(r) for j,r,a in pairs)) == 63, 'local part')
    return pairs


def states():
    for j,r,prior in unresolved():
        filename = f'group-{j//40:03d}.json'
        old = read(HERE/'starts'/filename)[j%40]
        extra = read(HERE/'results'/filename)[j%40]
        need(key(old) == key(extra) == key(r), 'same draw')
        row = old if prior == 'before_' else extra
        x, state = load(row)
        d = diagnostics(x,state)
        for k in ('utility','nmse','rate','side','overlap'):
            near(d[k],float(r[prior+k]))
        yield row, x, state, d, extra if prior == 'before_' else None


def columns(x,state,z,floor,box_tolerance):
    """Unscaled outward normals with multipliers' nonnegative offsets.

    We add a floor normal only as a sensitivity control. At a box wall
    or a visibility boundary we also charge the linearized slack.
    """
    w,t,r = state
    n = z['dimension']
    free = np.flatnonzero(z['free'])
    begin = n + N*int(x.enabled)
    v = encode(w) / np.linalg.norm(w)
    yield 'power', np.r_[v,np.zeros(len(z['g'])-n)], 0.
    for j,i in enumerate(free):
        gap = x.limits[i]-abs(r[i])
        if gap <= box_tolerance:
            d = np.zeros_like(z['g'])
            d[begin+j] = np.sign(r[i])
            yield 'box', d, max(0.,gap)
    for j, array in ((0,x.bs),(3,x.ris)):
        if not z['free'][j]:
            continue
        first = begin + int(z['free'][:j].sum())
        face, J, _, _ = normal(r[j:j+3])
        U = array.u[0]
        dots = U@face
        for i in np.flatnonzero(abs(dots)<=CUT):
            d = np.zeros_like(z['g'])
            d[first:first+3] = (-1. if dots[i]>0. else 1.)*(U[i]@J)
            yield 'ray', d, abs(dots[i])
    if floor and z['overlap']<ACTIVE:
        h,_ = differential(x,state,z)
        yield 'floor', -h, max(z['overlap']-FLOOR,0.)


def budget(x,state,z,include_floor=True,box_tolerance=1.e-12):
    # d = scale*u. A phase-RMS gradient is dual to sqrt(N)||delta_phi||.
    scale = np.ones_like(z['g'])
    first = z['dimension']
    scale[first:first+N*int(x.enabled)] = 1./math.sqrt(N)
    g = z['g']*scale
    items = [(k,v*scale,s) for k,v,s in columns(x,state,z,include_floor,box_tolerance)
             if np.linalg.norm(v*scale)>1.e-30]
    tags,raw,slack = zip(*items)
    M = np.stack(raw).T
    norm = np.linalg.norm(M,axis=0)
    A = M/norm
    b = np.array(slack)/norm
    options = []
    # Any nonnegative prices give a valid linearized bound. Keep the
    # tightest of four weighting scales and the all-zero control.
    for weight in (0.,.01,1.,100.,None):
        if weight is None:
            price = np.zeros(len(tags))
        else:
            B = np.vstack([A,(weight/RADIUS)*b])
            try:
                price,_ = nnls(B,np.r_[g,0.],maxiter=max(120,20*len(tags)))
            except (RuntimeError,np.linalg.LinAlgError):
                continue
        need((price>=0.).all() and np.isfinite(price).all(),'valid prices')
        gradient = g-A@price
        residual = float(np.linalg.norm(gradient))
        charge = float(price@b)
        options.append((RADIUS*residual+charge,residual,charge,price/norm,gradient))
    bound,residual,charge,prices,raw_gradient = min(options,key=lambda v:v[0])
    result = dict(linear_bound=bound,linear_norm=residual,charge=charge)
    for name in ('floor','ray','box'):
        p = [v for key0,v in zip(tags,prices,strict=True) if key0==name]
        result[name+'_normals'] = len(p)
        result[name+'_price'] = float(sum(p))
    return result,raw_gradient*scale


def initial_table():
    rows = []
    for a,x,state,d,extra in states():
        z = local(x,0,*state)
        near(z['value'],d['utility'])
        base = budget(x,state,z,False,0.)[0]
        edges = budget(x,state,z,False)[0]
        q = budget(x,state,z)[0]
        probe = pivots(x,state,d)[1]
        max_gain = max(probe.values())
        need(max_gain>CHANGE or d['side']>TOL,'trigger')
        rows.append(dict(id=a['id'],seed=a['seed'],exponent=x.b,weight=x.rho,
                         received=int(extra is None),value=d['utility'],overlap=d['overlap'],
                         min_abs_cosine=d['cosine'],ordinary=d['ordinary'],branch=d['side'],
                         finite_probe=max_gain,at_box=base['linear_bound'],
                         near_box=edges['linear_bound'],**q))
    return rows


if __name__=='__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--output',type=Path)
    par = args.parse_args()
    rows = initial_table()
    if par.output:
        with par.output.open('xb') as f:
            f.write(csv_text(rows).encode('utf8'))
    else:
        saved = list(read_tables(BASE,'models.csv'))
        need(len(rows)==len(saved) and all(key(v)==key(s) for v,s in zip(rows,saved)),
             'saved rows')
        for v,s in zip(rows,saved):
            for k in ('value','branch','finite_probe','linear_bound'):
                near(v[k],float(s[k]),1.e-8)
    print('Checked',len(rows),'local designs and their linearized constraints.')

