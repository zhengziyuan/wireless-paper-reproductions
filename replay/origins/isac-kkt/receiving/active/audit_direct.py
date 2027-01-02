"""Recompute all no-surface diagnostics from complex controls and public draws."""
import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path

import numpy as np

from positions import BASE, IDS, PS, controls, references, need, near
from direct import (GUARD, CHANGE, TOL, CUT, FLOOR, DIST, audit_pair, probes,
                    normal_test)
from visibility import check_ray
from review import target_powers

RAY_KEYS = ['id', 'seed', 'column', 'b', 'numpy', 'decimal', 'clearance', 'agrees']
POWER_KEYS = ['id', 'seed', 'A', 'B', 'T1', 'T2', 'decimal_A', 'decimal_margin']


def csv_output(items, fields=None):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fields or list(items[0]), lineterminator='\n')
    writer.writeheader()
    for item in items:
        writer.writerow({k: (int(v) if isinstance(v, (bool, np.bool_)) else v)
                         for k, v in item.items()})
    return buf.getvalue()


def high_precision(i, raw, states, d):
    """Compare both signs at grazing and both designated powers near the floor."""
    rays = []
    profiles = []
    p = PS[i]
    guard = 0. if p.b else GUARD
    for j, c in enumerate(d['rays']):
        seed = int(raw.seed[j])
        for col in np.flatnonzero(abs(c) <= guard+5.e-14):
            a = states[2][j, :3]
            precise = check_ray(p, seed, 1, int(col), a, 68)
            check = check_ray(p, seed, 1, int(col), a, 46)
            need(abs(precise-check) < 1.e-43 and abs(float(precise)-c[col]) < 3.e-15,
                 'independent direction cosine')
            rays.append(dict(id=i, seed=seed, column=int(col+1), b=p.b,
                             numpy=c[col], decimal=float(precise),
                             clearance=float(abs(precise))-guard,
                             agrees=int((c[col] > 0.) == (precise > 0))))
        if d['A'][j] < 1.e-10:
            witness = target_powers(raw.subset([j]), tuple(q[j] for q in states))
            need(abs(witness['decimal_overlap']/d['A'][j]-1.) < 2.e-6,
                 'weak target-power agreement')
            profiles.append(dict(id=i, seed=seed, A=d['A'][j], B=d['B'][j],
                                 T1=witness['target_1'], T2=witness['target_2'],
                                 decimal_A=witness['decimal_overlap'],
                                 decimal_margin=witness['decimal_clearance']))
    return rays, profiles


def raw_match(ref, old, trials, j):
    """Full-mask checks must recover the existing decision, including zero gains."""
    err = {}
    for k, name in [('utility','utility'), ('rate','rate'), ('nmse','nmse'),
                    ('w','w_residual'), ('rotation','rotation_residual'),
                    ('branch','branch'), ('slack','slack'), ('c','cosine')]:
        u = float(ref[name])
        diff = abs(float(old[k][j])-u)
        err[k] = diff
        need(diff <= (2.e-6 if k in ('rotation','branch','slack') else 1.e-8)*max(1.,abs(u)),
             ('original diagnostic', k, j+1, diff))
    for k, _ in DIST:
        observed = float(ref[k] if k in ref else ref[k+'_best'])
        err[k] = abs(float(trials['old_'+k][j])-observed)
        need(err[k] <= 1.e-8, 'original finite gain')
    rv = max(float(ref[w]) for w in ('w_residual','phase_residual','branch','slack'))
    rp = max(float(ref[k] if k in ref else ref[k+'_best']) for k,_ in DIST)
    need((rv <= TOL and rp <= CHANGE) == bool(trials['old_clear'][j]),
         'same full-mask decision')
    return err


def maxima(current, other):
    for k,v in other.items():
        current[k] = max(current.get(k, 0.), float(v))


def total_bits(values):
    return sum(int(t).bit_count() for t in values)


def tests_name(i):
    return f'tests/bs-{i:03d}.csv'


def verify_setting(i, raw, states, table=None):
    x, old, new, delta = audit_pair(raw, states)
    q, delta['trial'] = probes(raw, x, states, old, new)
    cert = normal_test(x, states[2], new)
    finite = np.maximum(q['micro'], q['tick'])
    independent = (cert['side'] <= TOL) & (finite <= CHANGE)
    disagreement = independent != q['clear']
    independent_error = abs(cert['fit']-new['branch'])
    touches, weak = high_precision(i, raw, states, new)
    rows = []
    incoming = {}
    risk = set(t['seed'] for t in touches
               if (not t['b'] and t['clearance'] <= 0.) or not t['agrees'])
    risk.update(w['seed'] for w in weak if w['decimal_margin'] <= 0.)
    for j, seed in enumerate(raw.seed):
        seed = int(seed)
        if table is not None:
            _, ref = table[i, seed]
            maxima(incoming, raw_match(ref, old, q, j))
        review = (not q['clear'][j] or disagreement[j] or seed in risk
                  or old['bridge'][j] <= CUT or q['retired'][j] != 0
                  or abs(new['side'][j]-old['side'][j]) > 1.e-7)
        rows.append(dict(id=i, seed=seed,
                         **{key: new[key][j] for key in ('rate', 'nmse', 'utility', 'A',
                             'B', 'T1', 'T2', 'c', 'w', 'rotation', 'ordinary',
                             'branch', 'slack', 'side')},
                         gx=new['g'][j, 0], gy=new['g'][j, 1], gz=new['g'][j, 2],
                         bridge=old['bridge'][j], old_side=old['side'][j],
                         fit=cert['fit'][j], charge=cert['charge'][j],
                         independent=independent[j], review=review,
                         **{name: v[j] for name,v in q.items()}))
    extrema = dict(max_power_error=np.max(new['power_error']), max_box=np.max(new['box']),
                   cone_difference=np.max(independent_error),
                   slack_difference=np.max(abs(cert['charge']-new['slack'])),
                   polar=np.max(cert['polar']), orthogonal=np.max(cert['perpendicular']),
                   side_change=np.max(abs(old['side']-new['side'])),
                   micro_change=np.max(abs(q['micro']-q['old_micro'])),
                   tick_change=np.max(abs(q['tick']-q['old_tick'])),
                   max_probe=np.max(finite), max_side=np.max(new['side']))
    p = PS[i]
    stat = dict(id=i, users=p.k, m=p.m, angular_limit_deg=p.bs, dbm=p.dbm,
                exponent=p.b, rho=p.rho,
                states=x.size, ordinary=int(np.sum(new['ordinary'] <= TOL)),
                old_clear=int(np.sum(q['old_clear'])), clear=int(np.sum(q['clear'])),
                different=int(np.sum(q['clear'] != q['old_clear'])),
                independent=int(np.sum(independent)), disputed=int(np.sum(disagreement)),
                review=sum(int(z['review']) for z in rows),
                weak=len(weak), contacts=len(touches), contact_risk=len(risk),
                nearest_bridge=int(np.sum(old['bridge'] < new['c'])),
                near_bridge=int(np.sum(old['bridge'] <= CUT)),
                near_real=int(np.sum(new['c'] <= CUT)),
                **{k:total_bits(q[k]) for k in ('moved','valid','old_valid','switch',
                                                 'old_switch','guard','weak','retired') if k != 'weak'},
                weak_trials=total_bits(q['weak']),
                bridge_only_cross=total_bits(q['old_switch'] & ~q['switch']))
    margins = dict(min_bridge=np.min(old['bridge']), min_c=np.min(new['c']),
                   min_bridge_trial=np.min(q['bridge_move']), min_c_trial=np.min(q['c_move']),
                   min_A=np.min(new['A']), min_B=np.min(new['B']))
    return rows, stat, extrema, margins, touches, weak, delta, incoming


def study(root):
    table = references()[0]
    summary, contacts, powers, review = [], [], [], []
    totals, by_b = Counter(), {0:Counter(), 2:Counter()}
    keys = ('states', 'ordinary', 'old_clear', 'clear', 'different', 'independent',
            'disputed', 'review', 'weak', 'contacts', 'contact_risk', 'nearest_bridge',
            'near_bridge', 'near_real', 'moved', 'valid', 'old_valid', 'switch',
            'old_switch', 'guard', 'retired', 'weak_trials', 'bridge_only_cross')
    high, low, physical, prior, files = {}, {}, {}, {}, {}
    for i in IDS:
        x, states = controls(i, root, table)
        trial = verify_setting(i, x, states, table)
        detail, tally, peak, minimum, contact, weak, delta, incoming = trial
        summary.append(dict(**tally, **peak, **minimum))
        totals.update({k:tally[k] for k in keys})
        by_b[x.b].update({k:tally[k] for k in keys})
        contacts.extend(contact)
        powers.extend(weak)
        review.extend([r['id'], r['seed']] for r in detail if r['review'])
        maxima(high, peak)
        maxima(physical, delta)
        maxima(prior, incoming)
        for k, v in minimum.items():
            low[k] = min(low.get(k, np.inf), float(v))
        files[tests_name(i)] = csv_output(detail)
    need(totals['states'] == len(table), 'all no-surface channels')
    need(totals['review'] == len(review), 'review labels')
    report = dict(settings=len(IDS), total=dict(totals),
                  by_exponent={str(b):dict(c) for b,c in by_b.items()},
                  maximum=high, minimum=low, invariance=physical, previous=prior,
                  review=review)
    files['diagnostics.csv'] = csv_output(summary)
    files['contacts.csv'] = csv_output(contacts, RAY_KEYS)
    files['weak.csv'] = csv_output(powers, POWER_KEYS)
    files['diagnostics.json'] = json.dumps(report, allow_nan=False, indent=2) + '\n'
    return report, files


def write_all(dest, files):
    dest.mkdir(parents=True)
    for k, body in files.items():
        path = dest / k
        path.parent.mkdir(exist_ok=True)
        with path.open('xb') as f:
            f.write(body.encode('utf-8'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=BASE,
                        help='folder containing controls/bs-*.csv')
    parser.add_argument('--output', type=Path, help='new directory for all diagnostics')
    args = parser.parse_args()
    result, files = study(args.inputs)
    if args.output:
        write_all(args.output, files)
    else:
        for name, text in files.items():
            need((BASE / name).read_text(encoding='utf-8') == text,
                 'local reference mismatch: ' + name)
    print(json.dumps(result, indent=2))
