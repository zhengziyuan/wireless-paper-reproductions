"""Re-evaluate every revised state and export the measured quantities."""
import csv
import io
import json
import math
from collections import Counter

from clean_model import ARCH, METHODS, banks, check_one, designs, need
from clean_timing import verify as check_clocks


def read(path):
    return json.loads(path.read_bytes())


def table(data):
    b = io.StringIO()
    writer = csv.DictWriter(b, list(data[0]), lineterminator='\n')
    writer.writeheader()
    for row in data:
        writer.writerow({k: format(v, '.14g') if isinstance(v, float) else v for k, v in row.items()})
    return b.getvalue()


def exposure(cfg, value):
    return max(value['power'])/cfg.power, value['gt']/cfg.limit


def quantities(cfg, point, figure, axis, scheme):
    single = bool(cfg.single)
    shape = cfg.antenna_shape
    record = point['methods'][scheme]
    z = record['sinr']
    total = math.fsum(math.log2(1.+v) for v in z)
    exposure_w, exposure_g = exposure(cfg, record)
    need(0 < exposure_w < 1.+1.e-7 and 0 <= exposure_g < 1.+1.e-7, 'physical use')
    return dict(figure=figure, x=axis, case=('S' if single else 'M')+f"{point['id']:03d}",
                scheme=scheme, layout='SST' if single else 'MSC', rows=shape[0], columns=shape[1],
                latitude=cfg.single, cells=cfg.cells, leo_db=cfg.leo_db, ground_db=cfg.ground_db,
                watts=cfg.power, limit=cfg.limit, value=total if figure == 12 else min(z),
                minimum=min(z), sum_rate=total, fixed_upper=record['upper'], relative_gap=record['gap'],
                max_power=max(record['power']), gt=record['gt'],
                **{'sinr_'+str(i+1): v for i, v in enumerate(z)})


def states(root):
    all_cases = {}
    audit = dict(angular_model='signed', attempts=3, groups={})
    for group, book in banks().items():
        files = sorted((root/'states').glob(group+'-*.json'))
        rows = [r for file in files for r in read(file)]
        need([r['id'] for r in rows] == list(range(len(book))), 'complete signed grid')
        checks, gaps, attempts, used, misses, unsettled = [], [], [], [], [], []
        for (cfg, i), row in zip(book.items(), rows):
            for method, e, gap in check_one(row, cfg):
                checks.append(e)
                gaps.append(gap)
                record = row['methods'][method]
                used.append(exposure(cfg, record))
                if 'control' in record:
                    ctrl = record['control']
                    for trial in ctrl['trials']:
                        attempts.append(trial)
                        if not trial['ok']:
                            misses.append([i, method, trial['seed']])
                    if not ctrl['trials'][ctrl['winner']]['ok']:
                        unsettled.append([i, method])
            all_cases[cfg] = row
        audit['groups'][group] = dict(configurations=len(rows), endpoints=len(checks),
              largest_dense_error=max(checks), largest_relative_gap=max(gaps),
              largest_power_fraction=max(a for a, _ in used), largest_gt_fraction=max(b for _, b in used),
              starts=len(attempts), missed_starts=misses, unresolved_selections=unsettled)
    need(sum(q['endpoints'] for q in audit['groups'].values()) == 1152, 'design coverage')
    return all_cases, audit


def curves(root):
    records, audit = states(root)
    data = []
    for figure, x, cfg in sorted(designs(), key=lambda a: (a[0], a[1])):
        for method in ARCH if figure >= 11 else METHODS:
            data.append(quantities(cfg, records[cfg], figure, x, method))
    counts = Counter(d['figure'] for d in data)
    need([counts[k] for k in range(2, 13)] == [128, 152, 96, 96, 72, 72, 120, 120, 120, 240, 144],
         'figure coverage')
    audit['simulation_rows'] = len(data)
    audit['figures'] = {str(g): n for g, n in sorted(counts.items())}
    groups = {}
    for method, baseline in (('AP-AO', 'AP-NoRIS'), ('MR-S-TS', 'MR-S-NoRIS'),
                             ('MR-TTS-TS', 'MR-TTS-NoRIS')):
        ratios = [row['methods'][method]['value']/row['methods'][baseline]['value']
                  for cfg, row in records.items() if not cfg.single]
        groups[method] = dict(reference=baseline, cases=len(ratios),
                              higher=sum(r > 1.+1.e-8 for r in ratios),
                              lowest_ratio=min(ratios), largest_ratio=max(ratios))
    audit['fixed_layout_comparisons'] = groups
    split = {}
    for method in ARCH:
        for leo in (0, 20):
            for lat in (1.25, 2.5):
                pair = [r for r in data if r['figure'] == 11 and r['scheme'] == method
                        and r['leo_db'] == leo and r['latitude'] == lat]
                left = {r['x']: r['value'] for r in pair if r['rows'] == 6}
                right = {r['x']: r['value'] for r in pair if r['rows'] == 4}
                need(len(left) == len(right) == 12 and set(left) == set(right), 'aperture pairing')
                ratios = [right[v]/left[v] for v in sorted(left)]
                split[f'{method}-{leo}-{lat:g}'] = dict(low=min(ratios), high=max(ratios),
                    four_rows_better=sum(v > 1.+1.e-8 for v in ratios))
    audit['four_rows_over_six'] = split
    # Architecture comparisons within matched budgets and fixed terminal geometry.
    configurations = {}
    for fig in (11, 12):
        for method in ARCH:
            for leo in (0, 20):
                family = [q for q in data if q['figure'] == fig and q['scheme'] == method and q['leo_db'] == leo]
                multiple = {q['x']: q['value'] for q in family if q['layout'] == 'MSC'}
                for lat in ((1.25, 2.5) if fig == 11 else (1.25,)):
                    for r in (6, 4):
                        other = {q['x']: q['value'] for q in family if q['latitude'] == lat and q['rows'] == r}
                        need(len(multiple) == 12 and set(multiple) == set(other), 'matched limits')
                        ratios = [multiple[x]/other[x] for x in multiple]
                        configurations[f'{fig}-{method}-{leo}-{lat:g}-{r}'] = dict(
                            multi_higher=sum(v > 1.+1.e-8 for v in ratios),
                            low=min(ratios), high=max(ratios))
    audit['multi_over_single'] = configurations
    response = {}
    for leo in (0, 10, 20):
        bank = [r['methods'] for cfg, r in records.items() if not cfg.single and cfg.leo_db == leo]
        response[str(leo)] = dict(
            cases=len(bank),
            ap_over_tts=sum(z['AP-AO']['value'] > z['MR-TTS-TS']['value']+1.e-8 for z in bank),
            tts_over_ap=sum(z['MR-TTS-TS']['value'] > z['AP-AO']['value']+1.e-8 for z in bank),
            tts_over_statistical=sum(z['MR-TTS-TS']['value'] > z['MR-S-TS']['value']+1.e-8 for z in bank))
    audit['same_layout'] = response
    dips = []
    for g in (2, 3, 4, 5):
        for method in METHODS:
            series = [q for q in data if q['scheme'] == method and q['figure'] == g]
            for a, b in zip(series, series[1:]):
                if b['value'] < a['value']-1.e-7*max(1., a['value']):
                    dips.append(dict(figure=g, method=method, start=a['x'], end=b['x'],
                                     drop=a['value']-b['value']))
    audit['downsteps_on_relaxed_budget'] = dips
    clocks = check_clocks(read(root/'clocks.json'))
    audit['clock_groups'] = 5*len(clocks)
    audit['timed_calls'] = sum(row['calls'] for row in clocks)
    return data, clocks, audit
