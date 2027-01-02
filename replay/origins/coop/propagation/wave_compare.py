"""Counterfactual evaluations separated from the fresh solves and figure renderer."""
import argparse
import math
from pathlib import Path
from statistics import median

import numpy as np

from propagate import COOP, HERE, channels, need
from wave_solve import RUNS, check
from wave_report import case, emit, matching, records
from wave_paths import finite, full, held, path_id
from clean_table import read, table
from clean_model import banks
from replay import decode, independent

PROFILES = ('signed', 'scalar', 'sphere', 'center')
EPS = 1.e-7


def previous(folder):
    bank = {}
    for group, book in banks().items():
        rows = [r for f in sorted((folder/'states').glob(group+'-*.json')) for r in read(f)]
        need([r['id'] for r in rows] == list(range(len(book))), 'signed states')
        for cfg, row in zip(book, rows):
            check(dict(row, profile='signed'), cfg, 'signed')
            bank[cfg] = row
    return bank


def metrics(point):
    z = point['sinr']
    return min(z), math.fsum(math.log2(1.+x) for x in z)


def gap(a, b):
    return max(abs(a[k]-b[k]) for k in a)


def refit(cfg, label, banks_by_model):
    row = dict(case=case(cfg, banks_by_model['sphere'][cfg]), method=label, path=path_id(cfg),
               leo_db=cfg.leo_db, ground_db=cfg.ground_db, watts=cfg.power, limit=cfg.limit)
    for profile in PROFILES:
        value, rate = metrics(banks_by_model[profile][cfg]['methods'][label])
        row[profile] = value
        row[profile+'_sum'] = rate
    return row


def held_tests(cfg, banks_by_model, residual, audit):
    link, rotations = {}, {}
    for profile in ('signed', 'scalar', 'plane', 'sphere'):
        link[profile], rotations[profile] = channels(cfg, profile)
    old, new = (banks_by_model[k][cfg] for k in ('signed', 'sphere'))
    for method in new['methods']:
        direct = method.endswith('NoRIS')
        fast = 'TTS' in method
        row_id = dict(case=case(cfg, new), method=method, path=path_id(cfg))
        flat = dict(**row_id)
        x, a, b, coeff = decode(old, link['signed'], method)
        *_, beam = independent(x, a, b, coeff, method)
        carry = {}
        for name in ('signed', 'scalar', 'plane', 'sphere', 'compensated'):
            fixed = name == 'compensated'
            phase = x.phase*rotations['sphere'] if fixed else x.phase
            ch = link['sphere' if fixed else name][direct]
            state = ch.moments(phase)
            out = held(state, fast, coeff, beam)
            carry[name] = out
            flat[name] = out['minimum']
            flat[name+'_raw'] = out['raw']
            flat[name+'_scale'] = out['scale']
            flat[name+'_power'] = out['power_ratio']
            flat[name+'_gt'] = out['gt_ratio']
        audit['old_error'] = max(audit['old_error'], abs(carry['signed']['raw']-old['methods'][method]['value']))
        audit['transport_error'] = max(audit['transport_error'], gap(carry['plane'], carry['compensated']))

        y, a, b, coeff = decode(new, link['sphere'], method)
        *_, beam = independent(y, a, b, coeff, method)
        saved = held(y, fast, coeff, beam)
        back = link['plane'][direct].moments(y.phase*rotations['sphere'].conj())
        audit['transport_error'] = max(audit['transport_error'], gap(saved, held(back, fast, coeff, beam)))
        audit['field_error'] = max(audit['field_error'], float(np.max(abs(y.h-back.h))),
                                   float(np.max(abs(y.geo-back.geo))))
        audit['dense_error'] = max(audit['dense_error'], gap(saved, full(y, fast, coeff, beam)))
        exact = full(y, fast, coeff, beam, residual)
        finite_row = dict(**row_id, nominal=saved['minimum'], nominal_raw=saved['raw'],
                          nominal_rate=saved['sum_rate'], **exact)
        yield flat, finite_row


def changes(data, left, right):
    ratios = [r[right]/r[left] for r in data]
    extreme = max(range(len(ratios)), key=lambda i: abs(math.log(ratios[i])))
    x = data[extreme]
    return dict(count=len(data), smallest_ratio=min(ratios), median_ratio=median(ratios),
                largest_ratio=max(ratios), higher=sum(t > 1.+EPS for t in ratios),
                lower=sum(t < 1.-EPS for t in ratios), example=[x['case'], x['method'], x[left], x[right]])


def pairs(ratios, left, right):
    # Ratios index two methods at a matched setting or two layouts at a matched limit.
    flips = [r for r in ratios if (r[left] > 1.+EPS and r[right] < 1.-EPS)
             or (r[left] < 1.-EPS and r[right] > 1.+EPS)]
    flips.sort(key=lambda r: -abs(math.log(r[right]/r[left])))
    return dict(pairs=len(ratios), before=sum(x[left] > 1.+EPS for x in ratios),
                after=sum(x[right] > 1.+EPS for x in ratios), flips=len(flips), examples=flips[:3])


def rankings(rows, controls):
    table_by_case = {}
    for r in rows:
        table_by_case.setdefault(r['case'], {})[r['method']] = r
    results = {}
    for m, b in (('AP-AO', 'MR-TTS-TS'), ('MR-TTS-TS', 'MR-S-TS'), ('MR-TTS-TS', 'MR-TTS-PA'),
                 ('MR-S-TS', 'MR-S-PA'), ('AP-AO', 'AP-NoRIS'), ('MR-S-TS', 'MR-S-NoRIS'),
                 ('MR-TTS-TS', 'MR-TTS-NoRIS')):
        for layout in ('M', 'S'):
            ratios = [dict(case=k, **{tag: v[m][tag]/v[b][tag] for tag in controls})
                      for k, v in table_by_case.items() if k.startswith(layout) and m in v and b in v]
            if ratios:
                results[layout+' '+m+' / '+b] = {
                    a+'-'+z: pairs(ratios, a, z) for a, z in zip(controls, controls[1:])}
    return results


def architectural(all_banks):
    data = {}
    for profile in PROFILES:
        for key, a, b, left, right in matching(all_banks[profile]):
            f, m, leo, lat, n = key
            k = (f, m, a, b)
            item = data.setdefault(k, dict(figure=f, method=m, multi=a, single=b,
                                           leo_db=leo, latitude=lat, rows=n))
            item[profile] = left/right
    need(len(data) == 288, 'architectural comparisons')
    return list(data.values())


def contrast(root=HERE, historical=COOP/'updated'):
    old = previous(historical)
    fresh, quality = {}, {}
    for mode in RUNS:
        fresh[mode], quality[mode] = records(root, mode)
    all_banks = dict(signed=old, **fresh)
    paths = {}
    replay = dict(old_error=0., transport_error=0., field_error=0., dense_error=0.)
    refits, commands, long_links = [], [], []
    for cfg, row in old.items():
        key = path_id(cfg)
        if key not in paths:
            paths[key] = finite(cfg)
        for name in row['methods']:
            refits.append(refit(cfg, name, all_banks))
        for fixed, long in held_tests(cfg, all_banks, paths[key][0], replay):
            commands.append(fixed)
            long_links.append(long)
    need(max(replay.values()) < 1.e-6, 'same states and commands')
    need(len(commands) == len(refits) == len(long_links) == 1152 and len(paths) == 13, 'matched records')
    for row in refits:
        if row['method'].endswith('NoRIS'):
            need(max(abs(row[t]-row['signed']) for t in RUNS) < 1.e-7, 'unchanged direct designs')
    active = [r for r in refits if not r['method'].endswith('NoRIS')]
    frozen = [r for r in commands if not r['method'].endswith('NoRIS')]
    need(len(active) == len(frozen) == 792, 'assisted designs')
    arch = architectural(all_banks)
    values = {(r['case'], r['method']): r for r in long_links}
    for r in arch:
        a, b = (values[(r[label], r['method'])] for label in ('multi', 'single'))
        k = 'minimum' if r['figure'] == 11 else 'sum_rate'
        r['exact_scaled'] = a[k]/b[k]
    summary = dict(replay=replay, quality=quality, refits={}, held={}, layouts={}, exact_legs={})
    for a, b in (('signed', 'scalar'), ('scalar', 'sphere'), ('sphere', 'center'), ('signed', 'sphere')):
        label = a+'-'+b
        summary['refits'][label] = changes(active, a, b)
        summary['layouts'][label] = {str(f): pairs([r for r in arch if r['figure'] == f], a, b)
                                     for f in (11, 12)}
    for a, b in (('signed', 'scalar'), ('scalar', 'plane'), ('plane', 'sphere'), ('plane', 'compensated')):
        summary['held'][a+'-'+b] = changes(frozen, a, b)
    summary['refit_ranks'] = rankings(refits, PROFILES)
    summary['refit_signed_vs_sphere'] = rankings(refits, ('signed', 'sphere'))
    summary['held_ranks'] = rankings(commands, ('signed', 'scalar', 'plane', 'sphere', 'compensated'))
    summary['held_clipped'] = {k: sum(r[k+'_scale'] < 1.-EPS for r in frozen)
                               for k in ('signed', 'scalar', 'plane', 'sphere', 'compensated')}
    summary['exact_legs'] = dict(raw=changes(long_links, 'nominal_raw', 'raw'),
                                 feasible=changes(long_links, 'nominal', 'minimum'),
                                 max_power_ratio=max(r['power_ratio'] for r in long_links),
                                 max_gt_ratio=max(r['gt_ratio'] for r in long_links),
                                 clipped=sum(r['scale'] < 1.-EPS for r in long_links))
    summary['exact_ranks'] = rankings(long_links, ('nominal', 'minimum'))
    summary['exact_layouts'] = {str(f): pairs([r for r in arch if r['figure'] == f], 'sphere', 'exact_scaled')
                                for f in (11, 12)}
    from impact import overview
    path_text = table([v[1] for v in paths.values()])
    return {'refits.csv': table(refits), 'held.csv': table(commands), 'long-links.csv': table(long_links),
            'matched.csv': table(arch), 'paths.csv': path_text, 'impact.svg': overview(path_text, summary),
            'contrast.json': summary}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root', type=Path, default=HERE)
    cli.add_argument('--previous', type=Path, default=COOP/'updated')
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    emit(args.out, contrast(args.root, args.previous))
