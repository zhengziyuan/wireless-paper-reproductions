"""Matched joint optimization with and without the two unused ray tests.

The same proposal, ordering, cap and stopping test are used in both arms.
The full derivative engine discards its two bridge columns before forming
the field, Jacobian and Hessian. Its minimum cosine is deliberately replaced
by that of the selected aperture before activating any angular constraint.
"""
from pathlib import Path
import argparse
import json
import math

import numpy as np

from positions import BASE, PS, IDS, rows, controls, references, need
from direct import (GUARD, CUT, TOL, CHANGE, FLOOR, MATERIAL, direct, mask, stable,
                    status, normal_test, perturb, DIST)
from audit_direct import csv_output, write_all, high_precision
from obstruction import BINARY
from second_order import local, retract, measures
from channels import rotation
from newton_phase import problem, spectral, trials, RADIUS, MAX_RADIUS
from horizon import orientation, model

CAP = 140


def solve(scene, initial, legacy, cap=CAP):
    """Paired full-power maximization. Each accepted step uses the physical score."""
    arm = scene if legacy else direct(scene)
    state = tuple(t.copy() for t in initial)
    w, t, r = (v[None] for v in state)
    cache = arm.channels(r)
    metrics = arm.metrics(w, arm.field(cache, t))
    need(arm.size == 1 and stable(arm, cache)[0] and metrics['overlap'][0] > FLOOR
         and metrics['inv'][0] > 0., 'admissible initial control')
    value = start = float(metrics['utility'][0])
    radius = RADIUS
    steps = tested = blocked = tangent = 0
    near_bridge = released = selected_released = 0
    reason = 'budget'
    for _ in range(cap):
        z = local(scene, 0, *state)
        need(abs(z['value']-value) <= 1.e-8*max(1., abs(value)), 'common objective')
        if max(measures(arm, z, state[2])) <= TOL:
            reason = 'ordinary'
            break
        c = mask(arm.channels(state[2][None]))
        z['grazing'] = float(np.min(abs(c)))
        bridge = scene.bs.u[0,-2:] @ rotation(state[2][None,:3])[0,:,2]
        near_bridge += int(np.min(abs(bridge)) <= CUT)
        face = None
        if z['grazing'] <= CUT:
            candidate = orientation(arm, z, state[2])
            if candidate[-1]['binding']:
                face = candidate
        success = False
        for freeze in (False, True):
            if freeze:
                radius = max(radius, .05)
            proposals = [problem(arm, z, state[2], freeze)[0]]
            if face is not None and not freeze:
                proposals.append(model(arm, z, face, spectral)[0])
                if radius < .005:
                    radius = .03
            for backtrack in range(9):
                candidates, notes = [], []
                for typ, propose in enumerate(proposals):
                    for shrink in (1., .25, .0625):
                        step = radius*shrink
                        d, predicted, length = propose(step)
                        if predicted <= 1.e-14 or backtrack >= 5:
                            d, predicted, length = propose(step, True)
                        if length < 1.e-13:
                            continue
                        candidates.append(retract(arm, *state, d, z['free']))
                        notes.append((predicted, step, length, typ))
                if not candidates:
                    break
                f = trials(arm, candidates)
                shadow = exposed(scene, candidates)
                released += int(np.sum(shadow))
                tested += len(f)
                blocked += int(np.sum(~np.isfinite(f)))
                threshold = np.maximum(1.e-14, 1.e-5*np.asarray([v[0] for v in notes]))
                eligible = f-value > threshold
                if not eligible.any():
                    radius /= 64.
                    continue
                j = int(np.argmax(np.where(eligible, f, -np.inf)))
                predicted, step, length, typ = notes[j]
                quality = (float(f[j])-value)/max(predicted, 1.e-16)
                if quality < .15:
                    step *= .5
                elif quality > .75 and length > .8*step:
                    step *= 2.
                radius = max(1.e-5, min(MAX_RADIUS, step))
                tangent += typ
                selected_released += int(shadow[j])
                value = float(f[j])
                state = candidates[j]
                steps += 1
                success = True
                break
            if success:
                break
        if not success:
            reason = 'no_step'
            break
    need(value >= start, 'physical monotonicity')
    return state, dict(initial=start, score=value, steps=steps, trials=tested,
                       blocked=blocked, along=tangent, exit=reason,
                       near_bridge=near_bridge, exposed=released,
                       selected_exposed=selected_released)


def exposed(scene, bank):
    """Log only actual eligible trials vetoed by the unused-column test."""
    outside = np.zeros(len(bank), dtype=bool)
    if scene.b:
        return outside
    arm = np.array([s[2][:3] for s in bank])
    raw = scene.bs.u[0, -2:] @ rotation(arm)
    idx = np.flatnonzero(np.min(abs(raw[:, :, 2]), axis=1) <= GUARD)
    if len(idx):
        x = direct(scene.subset(np.zeros(len(idx),dtype=int)))
        w, t, r = (np.stack([bank[j][k] for j in idx]) for k in range(3))
        cache = x.channels(r)
        d = x.metrics(w, x.field(cache, t))
        outside[idx] = stable(x, cache) & (d['overlap'] > FLOOR) & (d['inv'] > 0.)
    return outside


def terminal(i, raw, state, tag):
    """Always report unfiltered physical-path diagnostics, even in the control arm."""
    x = direct(raw)
    w, t, r = (v[None] for v in state)
    d = status(x, (w,t,r))
    check = normal_test(x, r, d)
    old = mask(raw.channels(r))
    batch = x.subset(np.zeros(12, dtype=int))
    angles = np.vstack([perturb(r, x.limits, j) for j in range(12)])
    cache = batch.channels(angles)
    u = batch.metrics(w, batch.field(cache, t))
    keep = (stable(batch, cache) & (u['overlap'] > FLOOR) & (u['inv'] > 0.)
            & np.any(angles != r, axis=1))
    gains = np.maximum(np.where(keep, u['utility']-d['utility'][0], 0.), 0.)
    # The old eligibility test is recorded only for comparison.
    bridge = raw.bs.u[0,-2:] @ rotation(angles[:,:3])
    allowed = keep & ((raw.b == 2) | (np.min(abs(bridge[:,:,2]), axis=1) > GUARD))
    old_gains = np.where(allowed,gains,0.)
    changes = ((mask(cache) > 0.) != (d['rays'][0] > 0.)).any(axis=1)
    full_changes = changes | ((bridge[:,:,2] > 0.) != (old[0,-2:] > 0.)).any(axis=1)
    bits = (1 << np.arange(12))
    flags = dict(moved=int(bits @ np.any(angles != r, axis=1)), valid=int(bits @ keep),
                 old_valid=int(bits @ allowed), switch=int(bits @ (keep & changes)),
                 old_switch=int(bits @ (allowed & full_changes)),
                 old_micro=float(max(old_gains[:6])), old_tick=float(max(old_gains[6:])))
    most = float(max(gains))
    peak = int(np.argmax(gains)) if most > 0. else -1
    need(abs(tag['score']-d['utility'][0]) < 1.e-8, 'terminal agrees with trial score')
    if tag['exit'] == 'ordinary' and d['ordinary'][0] > TOL:
        tag['exit'] = 'roundoff'
    touches, weak = high_precision(i, raw, (w,t,r), d)
    safe = all(q['clearance'] > 0. and q['agrees'] for q in touches)
    safe = safe and all(q['decimal_margin'] > 0. for q in weak)
    return dict(**tag, **flags, safe=int(safe), gx=float(d['g'][0,0]),
                gy=float(d['g'][0,1]), gz=float(d['g'][0,2]),
                **{k:float(d[k][0]) for k in ('rate','nmse','utility','A','B',
                'T1','T2','c','w','rotation','ordinary','branch','slack','side')},
                bridge=float(np.min(abs(old[0,-2:]))),
                fit=float(check['fit'][0]), charge=float(check['charge'][0]),
                micro=float(max(gains[:6])), tick=float(max(gains[6:])), axis=peak,
                clear=int(d['side'][0] <= TOL and most <= CHANGE),
                independent=int(check['side'][0] <= TOL and most <= CHANGE))


ROLES = ('band', 'neighbor', 'legacy', 'physical')
STOP = {'ordinary':0, 'no_step':1, 'budget':2, 'roundoff':3}


def endpoint_name(role, i):
    return f'results/{role}-{i:03d}.csv'


def search_name(i):
    return f'results/intervals-{i:03d}.csv'


def evaluate_arm(i, x, initial, row, role, axis, initial_gain):
    result, tag = solve(x, initial, role == 'legacy')
    before = float(row['utility'])
    need(abs(tag['initial']-before-initial_gain) <= 1.e-8, 'starting gain')
    d = terminal(i, x, result, tag)
    d['exit'] = STOP[d['exit']]
    gain = d['utility']-before
    promote = int(gain > MATERIAL and d['clear'] and d['independent'] and d['safe'])
    w, _, a = result
    vector = {f'{name}{j}':float(v) for name,t in [('real',w.real),('imag',w.imag)]
              for j,v in enumerate(t.ravel())}
    return dict(id=i, seed=int(x.seed[0]), start_axis=axis,
                start_angle=float(initial[2][axis-1]), before=before, gain=gain,
                promote=promote, **d, x=float(a[0]), y=float(a[1]), z=float(a[2]), **vector)


def setting(i, root, table):
    from openings import propose
    x, state = controls(i, root, table)
    points = rows(root / 'tests' / f'walls-{i:03d}.csv')
    forced = {int(r['seed']):r for r in points if int(r['selected'])}
    need(all(int(r['paired']) for r in forced.values()), 'paired nearby controls')
    proposals = propose(direct(x), state)
    roles = {k:[] for k in ROLES}
    for j, (pose, plan) in enumerate(proposals):
        seed = j+1
        raw = x.subset([j])
        _, ref = table[i, seed]
        w, t, a = (q[j] for q in state)
        if seed in forced:
            r = forced[seed]
            axis = int(r['axis'])
            for role in ROLES[:3]:
                center = role == 'band'
                trial = a.copy()
                trial[axis-1] = float(r['center' if center else 'neighbor'])
                inc = float(r['gain' if center else 'neighbor_gain'])
                q = evaluate_arm(i, raw, (w,t,trial), ref, role, axis, inc)
                roles[role].append(q)
        if pose is not None:
            q = evaluate_arm(i, raw, (w,t,pose), ref, 'physical',
                             plan['axis'], plan['initial_gain'])
            roles['physical'].append(q)
    files = {endpoint_name(role,i):csv_output(v) for role,v in roles.items()}
    files[search_name(i)] = csv_output([row for _,row in proposals])
    report = dict(id=i, interval_scores=sum(r['tested'] for _,r in proposals))
    for role, arm in roles.items():
        report[role] = dict(starts=len(arm), trials=sum(r['trials'] for r in arm),
                            steps=sum(r['steps'] for r in arm), cap=sum(r['exit']==2 for r in arm),
                            clear=sum(r['clear'] for r in arm), safe=sum(r['safe'] for r in arm),
                            exposed=sum(r['exposed'] for r in arm),
                            touched=sum(r['near_bridge']>0 for r in arm),
                            better=sum(r['gain']>MATERIAL for r in arm),
                            promoted=sum(r['promote'] for r in arm),
                            maximum=max(r['gain'] for r in arm))
    return files, report


def follow(root, first, stop):
    ids=[i for i in BINARY if first<=i<stop]
    need(ids and 0<=first<stop<=390, 'nonempty range of b=0, no-surface cases')
    reports, files = [], {}
    table = references()[0]
    for i in ids:
        outputs, report = setting(i, root, table)
        files.update(outputs)
        reports.append(report)
    return dict(settings=len(ids), records=reports), files


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=BASE)
    parser.add_argument('--first', type=int, default=0)
    parser.add_argument('--stop', type=int, default=390)
    parser.add_argument('--output', type=Path, required=True, help='new output directory')
    args = parser.parse_args()
    report, data = follow(args.inputs, args.first, args.stop)
    write_all(args.output, data)
    print(json.dumps(report, indent=2))
