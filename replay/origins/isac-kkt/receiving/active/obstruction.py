"""Counterfactual no-RIS mask test, separate from the prescribed local probes.

With the discontinuous (b=0) front-side mask, test exact zeros of each
discarded cosine along both BS normal coordinates. The old filter rejects
those points independently of their actual physical field. A nearby control
on the same *physical* branch tests whether the gain requires the old gap.
"""
import argparse
import math
from pathlib import Path
import json
from collections import Counter

import numpy as np

from positions import BASE, IDS, PS, need, controls, references
from direct import direct, GUARD, FLOOR, MATERIAL, mask, stable
from audit_direct import csv_output, write_all

BINARY = tuple(i for i in IDS if PS[i].b == 0)
LEVELS = (2.*GUARD, 4.*GUARD, 16.*GUARD)


def coefficients(u, angle, axis):
    x, y = angle[:2]
    if axis == 0:
        return (u[2]*math.cos(y), -u[1]*math.cos(y), u[0]*math.sin(y))
    return (u[2]*math.cos(x) - u[1]*math.sin(x), u[0], 0.)


def roots(coeff, level, limit):
    """A cos(angle) + B sin(angle) + C = level on [-limit, limit]."""
    a, b, c = coeff
    radius = math.hypot(a, b)
    if radius <= 1.e-14 or abs(level-c) > radius*(1.+1.e-14):
        return ()
    phi = math.atan2(b, a)
    alpha = math.acos(max(-1., min(1., (level-c)/radius)))
    candidates = set()
    for q in (phi+alpha, phi-alpha):
        y = math.remainder(q, 2.*math.pi)
        if abs(y) <= limit+1.e-14:
            candidates.add(max(-limit, min(limit, y)))
    return tuple(sorted(candidates))


def candidates(scene, angles):
    labels, poses, partners = [], [], {}
    skipped = 0
    for row, a in enumerate(angles):
        for link, u in enumerate(scene.bs.u[row, -2:]):
            for axis in (0, 1):
                coeff = coefficients(u, a, axis)
                if math.hypot(*coeff[:2]) <= 1.e-14:
                    skipped += 1
                    continue
                limit = scene.limits[axis]
                for root in roots(coeff, 0., limit):
                    center = len(poses)
                    partners[center] = []
                    pose = a.copy()
                    pose[axis] = root
                    poses.append(pose)
                    labels.append((row, axis, link))
                    choices = set()
                    for level in LEVELS:
                        for h in (-level, level):
                            choices.update(v for v in roots(coeff, h, limit)
                                           if 0. < abs(v-root) <= 1.e-3)
                    for v in sorted(choices, key=lambda q:(abs(q-root),q)):
                        partners[center].append(len(poses))
                        alt = pose.copy()
                        alt[axis] = v
                        poses.append(alt)
                        labels.append((row, axis, link))
    return labels, np.asarray(poses), partners, skipped


def evaluate(scene, state, labels, poses):
    N = len(labels)
    score = np.zeros(N)
    ok = np.zeros(N, dtype=bool)
    previous = np.zeros(N, dtype=bool)
    signs = np.zeros((N, 2*scene.k+66), dtype=bool)
    nearest = np.zeros(N)
    removed = np.zeros(N)
    w, t, _ = state
    for k in range(0, N, 256):
        ids = slice(k, min(N, k+256))
        rows = np.array([j for j,_,_ in labels[ids]])
        old = scene.subset(rows)
        x = direct(old)
        trial = x.channels(poses[ids])
        d = x.metrics(w[rows], x.field(trial, t[rows]))
        need(np.isfinite(d['utility']).all(), 'finite counterfactual scores')
        actual = mask(trial)
        signs[ids] = actual > 0.
        nearest[ids] = np.min(np.abs(actual), axis=1)
        old_cache = old.channels(poses[ids])
        removed[ids] = np.min(np.abs(mask(old_cache)[:, -2:]), axis=1)
        need(np.max(np.abs(old_cache[0]-trial[0])) < 1.e-10, 'no link to the surface')
        score[ids] = d['utility']
        ok[ids] = stable(x, trial) & (d['overlap'] > FLOOR) & (d['inv'] > 0.)
        previous[ids] = stable(old, old_cache) & ok[ids]
    return score, ok, previous, signs, nearest, removed


def disallowed(i, scene, states):
    base = direct(scene)
    w, t, a = states
    utility = base.metrics(w, base.field(base.channels(a), t))['utility']
    labels, poses, pairs, skipped = candidates(scene, a)
    f, valid, prior, signs, margin, bridge = evaluate(scene, states, labels, poses)
    log = []
    for k, twins in pairs.items():
        row, axis, path = labels[k]
        need(bridge[k] <= GUARD and not prior[k], 'retired band at root')
        twin = next((j for j in twins if prior[j]
                     and np.array_equal(signs[j], signs[k])), None) if valid[k] else None
        v = poses[k, axis]
        log.append(dict(id=i, seed=row+1, axis=axis+1, unused_path=path+1,
                        center=v, move=v-a[row, axis], bridge=bridge[k],
                        physical_min=margin[k], admissible=int(valid[k]), before=utility[row],
                        gain=f[k]-utility[row] if valid[k] else '',
                        paired=int(twin is not None),
                        neighbor=poses[twin, axis] if twin is not None else '',
                        distance=abs(poses[twin, axis]-v) if twin is not None else '',
                        neighbor_gain=f[twin]-utility[row] if twin is not None else '',
                        advantage=f[k]-f[twin] if twin is not None else '', selected=0))
    for seed in range(1, 101):
        allowed = [row for row in log if row['seed']==seed and row['admissible']]
        if allowed:
            # At most one new starting pose for a given beam and channel.
            best = max(allowed, key=lambda row:(row['gain'], -abs(row['move'])))
            best['selected'] = 1
    accepted = [r for r in log if r['admissible']]
    paired = [r for r in accepted if r['paired']]
    chosen = [r for r in accepted if r['selected']]
    count = dict(settings=1, states=len(a), degenerate_axes=skipped, zeros=len(log),
                 tests=len(poses), physical=len(accepted), paired=len(paired),
                 selected=len(chosen), paired_starts=sum(r['paired'] for r in chosen),
                 immediate=sum(r['gain'] > MATERIAL for r in accepted),
                 better_seed=sum(r['gain'] > MATERIAL for r in chosen),
                 neighbor_improves=sum(r['neighbor_gain'] > MATERIAL for r in paired),
                 exclusive=sum(r['gain'] > MATERIAL and r['neighbor_gain'] <= MATERIAL
                               for r in paired))
    peak = dict(fixed_gain=max((r['gain'] for r in accepted), default=0.),
                separation=max((r['distance'] for r in paired), default=0.),
                center_difference=max((abs(r['advantage']) for r in paired), default=0.),
                center_advantage=max((r['advantage'] for r in paired), default=0.))
    return log, count, peak


def stress(root):
    table = references()[0]
    counts = Counter()
    peaks, summary, files = {}, [], {}
    for i in BINARY:
        x, states = controls(i, root, table)
        records, stat, absolute = disallowed(i, x, states)
        counts.update(stat)
        for k, v in absolute.items():
            peaks[k] = max(peaks.get(k, -np.inf), float(v))
        summary.append(dict(id=i, **stat, **absolute))
        files[f'tests/walls-{i:03d}.csv'] = csv_output(records)
    result = dict(counts={k:int(v) for k,v in counts.items()}, maximum=peaks)
    files['obstruction.csv'] = csv_output(summary)
    files['obstruction.json'] = json.dumps(result, allow_nan=False, indent=2) + '\n'
    return result, files


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=BASE)
    parser.add_argument('--output', type=Path, help='new directory for the stress test')
    args = parser.parse_args()
    report, data = stress(args.inputs)
    if args.output:
        write_all(args.output, data)
    else:
        for name, text in data.items():
            need((BASE / name).read_text(encoding='utf-8') == text,
                 'local reference mismatch: ' + name)
    print(json.dumps(report, indent=2))
