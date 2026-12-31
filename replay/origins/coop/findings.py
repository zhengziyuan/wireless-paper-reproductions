"""Aggregate comparisons with the article and diagnostic controls."""
from collections import defaultdict
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from report import HERE, REFERENCE, rows, csv_text, stats, metrics, differences
from replay import iter_bank, need
from sweep import cases
from legacy_panel import controls
from aperture import load as wide_set, verify as verify_wide
from aperture_samples import verify as wide_samples


def delta(pairs):
    x = np.array(list(pairs))
    need(x.ndim == 2 and x.shape[1] == 2 and np.min(x) > 0., 'positive pair')
    d = x[:, 0]-x[:, 1]
    return dict(n=len(x), larger=int(np.sum(d > 1.e-6)), smaller=int(np.sum(d < -1.e-6)),
                median_ratio=float(np.median(x[:, 0]/x[:, 1])),
                min_ratio=float(np.min(x[:, 0]/x[:, 1])),
                max_ratio=float(np.max(x[:, 0]/x[:, 1])),
                min_change=float(np.min(d)), max_change=float(np.max(d)))


def innovations(lane, root=HERE):
    """Performance versus operating point. Each unique design gets one vote."""
    runs = [r for r in iter_bank(lane, root) if not r['settings']['single']]
    fields = [('AP-AO', 'AP-NoRIS'), ('AP-Route', 'AP-NoRIS'),
              ('MR-S-TS', 'MR-S-NoRIS'), ('MR-S-PA', 'MR-S-NoRIS'),
              ('MR-TTS-TS', 'MR-TTS-NoRIS'), ('MR-TTS-PA', 'MR-TTS-NoRIS'),
              ('MR-TTS-TS', 'MR-S-TS'), ('AP-AO', 'MR-TTS-TS'),
              ('AP-AO', 'MR-S-TS'), ('MR-S-TS', 'MR-S-PA'),
              ('MR-TTS-TS', 'MR-TTS-PA'), ('MR-S-Joint', 'MR-S-TS'),
              ('MR-TTS-Joint', 'MR-TTS-TS'), ('AP-Route', 'AP-AO')]
    out = {}
    for k in [None, 0, 10, 20]:
        m = [r['methods'] for r in runs if k is None or r['settings']['leo_db'] == k]
        out['all' if k is None else str(k)] = {
            f'{a} / {b}': delta((x[a]['value'], x[b]['value']) for x in m) for a, b in fields}
    return out


def architecture(lines):
    tested = defaultdict(dict)
    grid = cases()
    for z in lines:
        g = z['figure']
        if g not in (11, 12):
            continue
        c = grid[z['case']]
        tested[g, z['method'], c.leo_db, z['ordinal']][c.single] = z
    output = {}
    for g in (11, 12):
        for method in ('AP-AO', 'MR-TTS-TS'):
            for off in ([1.25, 2.5] if g == 11 else [1.25]):
                r = [z for (f, m, db, k), z in tested.items() if f == g and m == method]
                need(len(r) == 24, 'paired positions')
                output[f'{g} {method} {off}'] = {
                    lane: delta((a[0][lane.split('_')[0]], a[off][lane]) for a in r)
                    for lane in ('journal', 'base', 'signed', 'base_wide', 'signed_wide')}
    return output


def budget_steps(lines):
    out = {}
    for field in ('base', 'signed', 'base_joint', 'signed_joint'):
        grouped = defaultdict(list)
        for r in lines:
            if r['method'] not in ('AP-AO', 'MR-S-TS', 'MR-TTS-TS'):
                continue
            if r['figure'] in (2, 3, 4, 5) or (r['figure'] == 11 and r['series'].startswith('S_')):
                grouped[r['figure'], r['series']].append(r)
        losses = []
        pairs = 0
        for (g, label), seq in grouped.items():
            seq.sort(key=lambda z: z['x'])
            for x, y in zip(seq, seq[1:]):
                pairs += 1
                if y[field] < x[field]-1.e-6:
                    losses.append(dict(figure=g, series=label, cases=[x['case'], y['case']],
                                       lost=x[field]-y[field]))
        out[field] = dict(comparisons=pairs, declines=sorted(losses, key=lambda x: -x['lost']))
    return out


def aspect(lines, root):
    checks = verify_wide(root)
    banks = [z for r in wide_set(root) for z in r['methods'].values()]
    checks['unresolved_power'] = sum(not z['certified'] for z in banks)
    checks['failed_trials'] = sum(not a['ok'] for z in banks for a in z['control']['trials'])
    checks['failed_winners'] = sum(
        not z['control']['trials'][z['control']['winner']]['ok'] for z in banks)
    errors = {}
    for g in (11, 12):
        section = [z for z in lines if z['figure'] == g and 'base_wide' in z]
        sample = {key: stats([abs(z[key]-z['journal']) for z in section])
                  for key in ('base', 'base_wide', 'signed', 'signed_wide')}
        for key in ('base', 'signed'):
            sample[key+'_ratio'] = delta((z[key+'_wide'], z[key]) for z in section)
        for key in ('AP-AO', 'MR-TTS-TS'):
            part = [z for z in section if z['method'] == key]
            for lane in ('base', 'signed', 'base_wide', 'signed_wide'):
                gap = [abs(z[lane]-z['journal']) for z in part]
                sample[key+' '+lane] = dict(**stats(gap), within_0p001=sum(e <= .001 for e in gap))
        errors[str(g)] = sample
    return dict(validation=checks, sampled=wide_samples(root), single_only=errors)


def deviations(lines, earlier):
    with earlier.open(encoding='utf8', newline='') as source:
        data = {(int(x['figure']), int(x['ordinal']), x['method']): x
                for x in csv.DictReader(source)}
    need(len(data) == len(lines), 'reference keys')
    error = defaultdict(list)
    for row in lines:
        g = row['figure']
        old = data.pop((g, row['ordinal'], row['series']))
        val = row['journal']
        need(abs(val-float(old['reading'])) <= 1.e-10, 'same article reading')
        for label, v in [('base', row['base']), ('signed', row['signed']),
                         ('earlier_python', float(old['python']))]:
            error[g, label].append(abs(v-val))
            if label == 'base' and g < 11:
                error[g, row['method']].append(abs(v-val))
        if 'base_route' in row:
            error[g, row['method']+'_route'].append(abs(row['base_route']-val))
    return {str(g): {label: stats(v) for (f, label), v in error.items() if g == f}
            for g in range(2, 13)}


def attribution(lines, root=HERE):
    detail = controls(iter_bank('base', root))
    saved = {row['id']: row for row in detail}
    need(len(saved) == 109, 'all MSC controls')
    result = dict(cases=detail)
    gaps = defaultdict(list)
    for r in lines:
        g, k = r['figure'], r['method']
        if g >= 11 or k not in ('MR-TTS-NoRIS', 'MR-TTS-PA'):
            continue
        t = saved[r['case']]
        if k.endswith('NoRIS'):
            gaps[g, 'historical_direct'].append(abs(t['direct']-r['journal']))
        else:
            for key in ('ao_phase', 'diversity'):
                v = t[key]
                if v['supported']:
                    gaps[g, 'historical_'+key].append(abs(v['old']-r['journal']))
    result['deviations'] = {str(g): {k: stats(v) for (f, k), v in gaps.items() if g == f}
                            for g in range(2, 11)}
    for key in ('ao_phase', 'diversity'):
        r = [(cases()[z['id']], z[key]) for z in detail if z[key]['supported']]
        result[key] = dict(evaluable=len(r), violation=sum(z['gt']-cfg.limit > 1.e-8
                           or z['peak']-cfg.power > 1.e-7 for cfg, z in r),
                           gt_excess=max(z['gt']-cfg.limit for cfg, z in r),
                           power_excess=max(z['peak']-cfg.power for cfg, z in r),
                           max_gap=max(z['gap'] for cfg, z in r))
    return result


def power_control(lines, root=HERE):
    data = json.loads((root/'diagnostics.json').read_bytes())['alternative']
    error = defaultdict(list)
    for z in lines:
        if z['figure'] != 2 or not z['method'].endswith('NoRIS'):
            continue
        r = data[z['ordinal']]
        need(r['power'] == z['x'], 'probe power')
        k = z['method']
        error['caption '+k].append(abs(z['base']-z['journal']))
        error['10dB '+k].append(abs(r['direct'][k]['value']-z['journal']))
        if k == 'MR-TTS-NoRIS':
            error['10dB historical '+k].append(abs(r['legacy']-z['journal']))
    return {k: stats(v) for k, v in error.items()}


def summarize(lines, prior=REFERENCE.with_name('comparison.csv'), root=HERE):
    return dict(ordinate_count=len(lines), differences=differences(lines),
                comparison=deviations(lines, prior), budget_steps=budget_steps(lines),
                audit={k: metrics(k, root) for k in ('base', 'signed')},
                same_layout={k: innovations(k, root) for k in ('base', 'signed')},
                multi_vs_single=architecture(lines), aspect=aspect(lines, root), power_probe=power_control(lines, root),
                coefficient_probe=attribution(lines, root))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('directory', type=Path)
    cli.add_argument('--paper', type=Path, default=REFERENCE)
    args = cli.parse_args()
    obs = rows(args.paper)
    summary = summarize(obs, args.paper.with_name('comparison.csv'))
    args.directory.mkdir(parents=True, exist_ok=False)
    (args.directory/'comparison.csv').write_bytes(csv_text(obs).encode())
    (args.directory/'summary.json').write_bytes(json.dumps(
        summary, indent=1, allow_nan=False, ensure_ascii=False).encode()+b'\n')
