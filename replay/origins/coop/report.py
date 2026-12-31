"""Figure identities, plotted quantities and validation statistics from released endpoints."""
import csv
import io
import json
from collections import Counter
from pathlib import Path

import numpy as np

from replay import HERE, iter_bank, need
from sweep import mapping, cases
from aperture import load as wide_set

REFERENCE = HERE.parents[1]/'strict'/'validation'/'cooperative-figures-20261229'/'journal.json'


def stats(a):
    q = np.asarray(a)
    return dict(n=int(q.size), mean=float(q.mean()), median=float(np.median(q)),
                q95=float(np.percentile(q, 95.)), peak=float(q.max()))


def value(q, rate):
    if rate:
        return float(np.log2(1.+np.asarray(q['sinr'])).sum())
    return min(q['sinr'])


def alternatives(r, method, rate, prefix):
    methods = r['methods']
    y = value(methods[method], rate)
    z = {prefix: y}
    if '-' in method and not method.endswith('NoRIS'):
        stem = method.rsplit('-', 1)[0]
        if stem+'-Joint' in methods:
            z[prefix+'_joint'] = value(methods[stem+'-Joint'], rate)
        if stem+'-Route' in methods and not method.endswith('TS'):
            z[prefix+'_route'] = value(methods[stem+'-Route'], rate)
    return z


def rows(paper=REFERENCE, root=HERE):
    ref = json.loads(paper.read_bytes())
    target = {(r['figure'], r['ordinal'], r['method']):r for r in ref['ordinates']}
    x = list(iter_bank('base', root))
    y = list(iter_bank('signed', root))
    need(len(x) == len(y) == len(cases()), 'complete banks')
    extra = {(r['settings']['signed'], r['id']): r for r in wide_set(root)}
    lines = []
    grid = cases()
    for g, k, label, i, method in mapping():
        t = target.pop((g, k, label))
        cfg = grid[i]
        v = (cfg.power if g < 4 else cfg.cells if 6 <= g <= 7 else
             cfg.ground_db if 8 <= g <= 10 else cfg.limit)
        need(abs(v-t['x']) < 1.e-10, 'physical abscissa')
        a = dict(figure=g, ordinal=k, series=label, x=v, case=i,
                 method=method, journal=t['reading'], read_as=t['read_as'])
        a.update(alternatives(x[i], method, g == 12, 'base'))
        a.update(alternatives(y[i], method, g == 12, 'signed'))
        if cfg.single:
            for key in ('base', 'signed'):
                z = extra[key == 'signed', i]
                a[key+'_wide'] = value(z['methods'][method], g == 12)
        a.update(base_gap=a['base']-a['journal'], signed_gap=a['signed']-a['journal'])
        lines.append(a)
    need(not target and len(lines) == 1128, 'one-to-one')
    return lines


def csv_text(items):
    output = io.StringIO(newline='')
    keys = list(dict.fromkeys(k for row in items for k in row))
    writer = csv.DictWriter(output, keys, lineterminator='\n')
    writer.writeheader()
    writer.writerows(items)
    return output.getvalue()


def differences(lines):
    a = {}
    for g in range(2, 13):
        section = [z for z in lines if z['figure'] == g]
        s = {}
        for lane in ('base', 'signed'):
            gap = [abs(z[lane+'_gap']) for z in section]
            s[lane] = dict(**stats(gap), within_0p001=sum(e <= .001 for e in gap),
                           within_0p01=sum(e <= .01 for e in gap))
        a[str(g)] = s
    return a


def metrics(lane, root=HERE):
    samples = {}
    for f in sorted((root/'samples'/lane).glob('batch-*.json')):
        for r in json.loads(f.read_bytes()):
            need(r['id'] not in samples, 'unique MC batch')
            samples[r['id']] = r['methods']
    runs = list(iter_bank(lane, root))
    need(len(samples) == len(runs), 'MC and optimization banks')
    paired = []
    gt = []
    gt_error = []
    err = []
    gaps = []
    peak_load = []
    gt_excess = []
    power_excess = []
    paired_baseline = []
    paired_sign = []
    starts = []
    winners = []
    variation = []
    first = {}
    ap = []
    joint = []
    weights = []
    pathways = []
    failed = []
    selected = []
    warnings = []
    for r in runs:
        m = r['methods']
        id_ = r['id']
        obs = samples[id_]
        need(obs.keys() == m.keys(), 'MC endpoint keys')
        for key, z in m.items():
            q = obs[key]
            delta = np.abs(np.asarray(q['sinr'])-np.asarray(z['sinr']))
            err.extend(delta)
            paired.extend(delta/np.asarray(q['se']))
            gt.append(abs(q['gt']-z['gt'])/q['gt_se'])
            gt_error.append(abs(q['gt']-z['gt']))
            gaps.append(z['gap'])
            peak_load.append(max(z['power'])/r['settings']['power'])
            gt_excess.append(z['gt']-r['settings']['limit'])
            power_excess.append(max(z['power'])-r['settings']['power'])
            if not key.endswith('NoRIS'):
                base = key.rsplit('-', 1)[0]+'-NoRIS'
                target = np.asarray(z['sinr'])-np.asarray(m[base]['sinr'])
                sample = np.asarray(q['sinr'])-np.asarray(obs[base]['sinr'])
                se = np.asarray(q['paired_se'])
                need(np.min(se) > 0., 'positive standard errors for paired differences')
                paired_baseline.extend(np.abs(sample-target)/se)
                paired_sign.extend(np.sign(sample) == np.sign(target))
            if not z['certified']:
                warnings.append([id_, key, z['gap']])
            meta = z.get('control', {})
            if 'winner' in meta:
                winners.append(str(meta['winner']))
                variation.append(float(np.ptp([i['value'] for i in meta['trials']])))
                if meta['trials'][0]['ok']:
                    first.setdefault(key, []).append(z['value']-meta['trials'][0]['value'])
                if 'endpoint_phase_gradient' in meta:
                    ap.append(meta['endpoint_phase_gradient'])
                for trial in meta['trials']:
                    starts.append(trial)
                    if not trial['ok']:
                        failed.append([id_, key, trial['seed'], trial['residual'], trial['max_power_gap']])
                if not meta['trials'][meta['winner']]['ok']:
                    selected.append([id_, key])
            if key.endswith('Joint'):
                joint.append(meta)
                weights.append(z['value']-meta['value'])
        if 'AP-Route' in m:
            pathways.append(m['AP-Route']['value']-m['AP-Joint']['value'])
    return dict(cases=len(runs), endpoints=len(gaps), price=stats(gaps),
                worst_satellite_load=max(peak_load),
                max_power_excess=max(0., max(power_excess)), max_gt_excess=max(0., max(gt_excess)),
                uncertified=warnings, trials=len(starts), failed_starts=failed,
                unresolved_winners=selected, winning_start=dict(Counter(winners)),
                within_setting_range=stats(variation), ap_gradient_after_active=stats(ap),
                gain_from_additional_starts={key: dict(**stats(a), improved=sum(v > 1.e-6 for v in a))
                                             for key, a in first.items()},
                steps=sum(z['steps'] for z in starts),
                high_residual=float(max(z['residual'] for z in starts)),
                joint_gain=stats(weights), joint_controls=len(joint),
                joint_status=dict(Counter(str(z['status']) for z in joint)),
                joint_gradient=stats([z['infnorm'] for z in joint]),
                unresolved_joint_trials=sum(z['unresolved'] for z in joint),
                association_gain=stats(pathways),
                association_improved=sum(v > 1.e-6 for v in pathways),
                association_trials=sum(len(r.get('associations', [])) for r in runs),
                association_unresolved=sum(not z['ok'] for r in runs for z in r.get('associations', [])),
                paired_draws=1000, sinr_mc=stats(err), standardized_sinr=stats(paired),
                gt_mc=stats(gt_error), standardized_leakage=stats(gt),
                direct_contrast=stats(paired_baseline), same_sign_vs_direct=int(np.sum(paired_sign)))
