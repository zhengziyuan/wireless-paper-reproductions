"""Generate Figures 2–12 from one fresh physical solution bank, with no other runs."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path

from propagate import HERE, need
from wave_solve import RUNS, check
from clean_model import ARCH, METHODS, banks, designs
from clean_table import quantities, read, table
from panels import layouts, strategies

COUNTS = (128, 152, 96, 96, 72, 72, 120, 120, 120, 240, 144)
STAMP = {'sphere': 'RIS–USER SPHERICAL PHASE', 'center': 'CENTERED RIS · SPHERICAL PHASE',
         'scalar': 'REVERSED RIS AXES · PLANE WAVE'}


def case(cfg, row):
    return ('S' if cfg.single else 'M') + f"{row['id']:03d}"


def records(root, profile):
    result, audit = {}, {}
    for group, book in banks().items():
        pages = sorted((root/profile/'states').glob(group+'-*.json'))
        rows = [r for f in pages for r in read(f)]
        need([r['id'] for r in rows] == list(range(len(book))), 'complete ordered bank')
        err, gaps, trials, misses, uncertain, resources, gradients = [], [], [], [], [], [], []
        corrections, uncertified = [], []
        for (cfg, i), row in zip(book.items(), rows):
            err.append(check(row, cfg, profile))
            for label, rec in row['methods'].items():
                gaps.append(rec['gap'])
                if 'price_correction' in rec:
                    corrections.append(dict(case=case(cfg, row), method=label, **rec['price_correction'],
                                            final_gap=rec['gap'], final_value=rec['value']))
                if not rec['certified']:
                    uncertified.append([i, label])
                resources.append((max(rec['power'])/cfg.power, rec['gt']/cfg.limit))
                if 'control' in rec:
                    c = rec['control']
                    trials.extend(c['trials'])
                    if not c['trials'][c['winner']]['ok']:
                        uncertain.append([i, label])
                    if 'endpoint_phase_gradient' in c:
                        gradients.append(c['endpoint_phase_gradient'])
                    for item in c['trials']:
                        if not item['ok']:
                            misses.append([i, label, item['seed']])
            result[cfg] = row
        audit[group] = dict(settings=len(rows), endpoints=len(gaps), max_dense_error=max(err),
                            max_gap=max(gaps), max_power_ratio=max(x for x, _ in resources),
                            max_gt_ratio=max(x for _, x in resources), starts=len(trials),
                            max_selected_ap_gradient=max(gradients), missed_starts=misses,
                            unresolved_selections=uncertain, price_corrections=corrections,
                            uncertified_power=uncertified)
    need(sum(g['endpoints'] for g in audit.values()) == 1152, 'endpoint count')
    return result, audit


def series(bank):
    data = []
    for f, x, cfg in sorted(designs(), key=lambda z: z[:2]):
        for strategy in ARCH if f >= 11 else METHODS:
            data.append(quantities(cfg, bank[cfg], f, x, strategy))
    counts = Counter(d['figure'] for d in data)
    need(tuple(counts[f] for f in range(2, 13)) == COUNTS, 'figure coverage')
    return data


def matching(bank):
    """Only matched total transmit budgets, antenna counts, geometry and fading."""
    for leo in (0, 20):
        for f in (11, 12):
            family = [(x, cfg) for fig, x, cfg in designs() if fig == f and cfg.leo_db == leo]
            multi = {x: cfg for x, cfg in family if not cfg.single}
            for x, other in family:
                if not other.single:
                    continue
                cfg = multi[x]
                need(math.isclose(cfg.power*3, other.power) and cfg.limit == other.limit, 'paired budget')
                for m in ARCH:
                    def score(c):
                        z = bank[c]['methods'][m]['sinr']
                        return min(z) if f == 11 else math.fsum(math.log2(1.+y) for y in z)
                    key = (f, m, leo, other.single, other.antenna_shape[0])
                    yield key, case(cfg, bank[cfg]), case(other, bank[other]), score(cfg), score(other)


def findings(bank, data):
    match = {}
    for key, _, _, a, b in matching(bank):
        match.setdefault('-'.join(map(str, key)), []).append(a/b)
    need(len(match) == 24 and all(len(x) == 12 for x in match.values()), 'paired layouts')
    def summary(values):
        return dict(higher=sum(z > 1.+1.e-8 for z in values), cases=len(values),
                    low=min(values), high=max(values))
    result = {'multi_over_single': {k: summary(v) for k, v in match.items()}}
    result['multi_vs_direct'] = {}
    for label, other in (('AP-AO', 'AP-NoRIS'), ('MR-S-TS', 'MR-S-NoRIS'),
                         ('MR-TTS-TS', 'MR-TTS-NoRIS')):
        family = [row['methods'] for cfg, row in bank.items() if not cfg.single]
        result['multi_vs_direct'][label] = summary([r[label]['value']/r[other]['value'] for r in family])
    for label, other in (('AP-AO', 'MR-TTS-TS'), ('MR-TTS-TS', 'MR-S-TS')):
        group = {}
        for leo in (0, 10, 20):
            family = [r['methods'] for cfg, r in bank.items() if not cfg.single and cfg.leo_db == leo]
            group[str(leo)] = summary([r[label]['value']/r[other]['value'] for r in family])
        result[label+'_over_'+other] = group
    drops = []
    for f in range(2, 6):
        for label in METHODS:
            points = [p for p in data if p['figure'] == f and p['scheme'] == label]
            for a, b in zip(points, points[1:]):
                if b['value'] < a['value']-1.e-7*max(1., a['value']):
                    drops.append(dict(figure=f, scheme=label, x1=a['x'], x2=b['x'],
                                      drop=a['value']-b['value']))
    result['budget_downsteps'] = drops
    return result


def artifacts(root=HERE, profile='sphere'):
    bank, audit = records(root, profile)
    data = series(bank)
    plots = {}
    for f in range(2, 13):
        page = (strategies if f < 11 else layouts)(f, [d for d in data if d['figure'] == f])
        need(page.count('SIGNED DIRECTIONS') == 1, 'model label')
        page = page.replace('50 W per satellite', '50 W cap per satellite')
        page = page.replace('48 transmit elements and 150 W total', '48 transmit elements and 150 W total budget')
        plots[f'figure-{f:02d}.svg'] = page.replace('SIGNED DIRECTIONS', STAMP[profile])
    summary = dict(profile=profile, groups=audit, rows=len(data), figure_counts=dict(zip(range(2, 13), COUNTS)),
                   **findings(bank, data))
    return dict(plots=plots, curves=table(data), audit=summary)


def emit(destination, products):
    destination.mkdir(parents=True, exist_ok=True)
    for name, content in products.items():
        if not isinstance(content, str):
            content = json.dumps(content, allow_nan=False, separators=(',', ':'))+'\n'
        with (destination/name).open('x', encoding='utf8', newline='\n') as fp:
            fp.write(content)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root', type=Path, default=HERE)
    cli.add_argument('--profile', choices=RUNS, default='sphere')
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    out = artifacts(args.root, args.profile)
    emit(args.out, {'audit.json': out['audit'], 'curves.csv': out['curves'], **out['plots']})
