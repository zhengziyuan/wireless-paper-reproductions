"""Build report files only from the stages in a single verified workspace."""
from dataclasses import asdict
import itertools
import math
import re
import statistics
import xml.etree.ElementTree as ET

from run_store import bytes_of, digest, inventory, load, require, save
from fresh_models import corrected_figures as charts, corrected_rows as rows, locations, measure


def short_times(logs):
    result = []
    for log in logs:
        for method in ('Trust', 'Alternating'):
            for component in ('total', 'phase', 'elapsed'):
                values = [r[component]*1000/log['n'] for r in log['records'] if r['method'] == method]
                require(len(values) == 3, 'Clock repetitions')
                result.append(dict(users=log['users'], method=method, component=component,
                                   runs=len(values), mean=statistics.mean(values), minimum=min(values),
                                   maximum=max(values), unit='ms/channel'))
    return result


def short_steps(record, clock):
    out = []
    for method in ('Direct', 'Random', 'Alternating', 'Joint'):
        curve = record['methods'][method]['mean_path']
        if method == 'Alternating':
            require(len(curve) == 101 and max(abs(x-y) for x, y in
                    zip(curve, clock['trace'][:101], strict=True)) < 2.e-7, 'AO trace')
            curve = clock['trace']
        require(len(curve) >= 121 and min(b-a for a, b in itertools.pairwise(curve)) >= -1.e-10,
                'Monotonic trajectory')
        for j, score in enumerate(curve[:121]):
            out.append(dict(step=j, method=method, mean=score, unit=rows.UNIT, n=clock['n'],
                            se=clock['trace_se'][j] if method == 'Alternating' else None))
    return out


def quantiles(panels):
    out = []
    for name, records in panels.items():
        for method, raw in records.items():
            values = sorted(raw)
            for percent in range(101):
                rank = max(1, (len(values)*percent+99)//100)
                out.append(dict(panel=name, method=method, percent=percent, rank=rank,
                                rate=values[rank-1], unit=rows.UNIT, n=len(values), minimum_for_zero=True))
    return out


def short_fields(study):
    """Keep the same 1,000 evaluation channels even in the two-start previews."""
    out, pairs = [], []
    for label in ('common', 'requested'):
        for d in (0, 10, 20):
            for a in rows.read(f'common-limit-{d}.json'):
                u = a['U']
                if study.mode == 'sample' and (d, u) != (20, 6):
                    continue
                opt = a['profiles'][label]
                upper = a['bounds'][1]
                ok = opt['feasible']
                require(opt['target'] <= upper['lower'] if ok else opt['target'] > upper['upper'],
                        'Protection status')
                idx = 6*(d//10)+u-1 if label == 'common' else 18
                if ok:
                    q = rows.read(f'common-fields/field-{idx:02}.json')
                    require((q['profile'], q['db'], q['U'], q['starts'], q['target']) ==
                            (label, d, u, study.starts, opt['target']), 'Field identity')
                    designs = q['designs']
                    for method, base in (('AO', 'TwoStage'), ('AO', 'NoRIS'), ('TwoStage', 'NoRIS')):
                        x, y = [designs[key]['mc']['samples'] for key in (method, base)]
                        diff = [i-j for i, j in zip(x, y, strict=True)]
                        pairs.append(dict(profile=label, rician_db=d, users=u, policy=method, reference=base,
                                          mean_difference=statistics.mean(diff), n=len(diff),
                                          paired_se=statistics.stdev(diff)/math.sqrt(len(diff)), unit=rows.UNIT))
                for k in rows.STAT:
                    record = dict(profile=label, rician_db=d, users=u, target=opt['target'],
                                  lower=upper['lower'], upper=upper['upper'], feasible=ok, method=k,
                                  moment=None, mc=None, se=None, unit=rows.UNIT, peak_outage=None,
                                  stops=None, chosen_stopped=None, starts=None, n=None, record=None)
                    if ok:
                        b = designs[k]
                        m, se = rows.stats(b['mc']['samples'])
                        require(abs(m-b['mc']['mean']) < 1.e-8 and abs(se-b['mc']['se']) < 1.e-8,
                                'Sample statistics')
                        record.update(moment=b['score'], mc=m, se=se, peak_outage=max(b['mc']['outage']),
                                      stops=sum(t['stopped'] for t in b['trials']),
                                      chosen_stopped=b['trials'][b['index']]['stopped'],
                                      starts=study.starts, n=study.evaluation, record=idx)
                    out.append(record)
    return out, pairs


def reduced(study, logs):
    """Small previews have different sample counts from the full-panel validator."""
    r = rows.record('4b', 6)
    high, means = rows.distribution('4b')
    data5 = {'5': {k: r['raw'][k] for k in rows.STRATEGIES}}
    stats, pairs = short_fields(study)
    tables = {2: short_steps(r, logs[-1]), 3: short_times(logs), 4: rows.sweep('4b', 6, 6),
              5: quantiles(data5), 6: means, 10: stats}
    if study.mode == 'preview':
        low, _ = rows.distribution('4a')
        pool = {'10 dB': low, '20 dB': high}
        tables.update({4: rows.sweep('4a', 1, 6)+rows.sweep('4b', 1, 6), 7: quantiles(pool),
                       8: rows.sweep('8a', 0, 8)+rows.sweep('8b', 0, 7), 9: rows.sweep('9', 1, 7)})
    diffs = rows.paired(tables[4]+tables.get(8, [])+tables.get(9, []))
    svg = {2: charts.iterations(tables[2]), 5: charts.curves(data5, False), 6: charts.bars(means)}
    if study.mode == 'preview':
        require([len(tables[i]) for i in range(2, 11)] == [484, 36, 72, 606, 36, 1212, 102, 42, 108],
                'Preview coverage')
        svg.update({3: charts.timing(tables[3]), 7: charts.curves(pool, True), 10: charts.shared(stats)})
        for i in (4, 8, 9):
            svg[i] = charts.sweeps(i, tables[i], diffs)
    files = {f'fig{i:02}.csv': rows.write_table(t) for i, t in tables.items()}
    files.update({f'fig{i:02}.svg': s for i, s in svg.items()})
    files['statistical-pairs.csv'] = rows.write_table(pairs)
    files['instant-pairs.csv'] = rows.write_table(diffs)
    return files


def local_labels(study, filename, svg):
    """A fresh benchmark cannot inherit the label of the machine used for the paper."""
    is_clock = filename == 'fig03.svg'
    if is_clock:
        svg = svg.replace('Intel Core i7-10700', 'Local CPU')
    if study.mode != 'full':
        n = study.draws
        if filename != 'fig10.svg':
            svg = re.sub(r'1,000 (?=paired |alternating |draws)', f'{n} ', svg)
            svg = svg.replace('6,000 rates', f'{6*n} rates')
        label = study.mode.upper() + ' ONLY'
        note = f'{label}   /   {n} draws per setting. Short tests do not estimate the paper curves.'
        if is_clock:
            note = f'{label}   /   {n} draws per batch. Zero CPU ticks are below timer resolution.'
        if filename == 'fig10.svg':
            note = f'{label}   /   {study.starts} starts per method. Evaluation still uses 1,000 channels.'
        svg = svg.replace('<title>', '<title>'+label+'  /  ', 1)
        # The preview banner occupies a new row below the original SVG.
        head = re.search(r'height="(\d+)" viewBox="0 0 (\d+) \1"', svg)
        require(head is not None and svg.endswith('</svg>'), 'Unexpected SVG viewport')
        h, w = map(int, head.groups())
        viewport = f'height="{h+41}" viewBox="0 0 {w} {h+41}"'
        svg = svg.replace(head.group(), viewport, 1)
        svg = (svg[:-6]+f'<rect y="{h}" width="{w}" height="41" fill="#112f45"/>'
               f'<text x="32" y="{h+26}" font-family="sans-serif" font-size="16" '
               f'font-weight="700" fill="white">{note}</text></svg>')
    ET.fromstring(svg)
    return svg


def recipients(study):
    """Make visible how many candidate hotspot streams receive a nonzero rate."""
    out = []
    for i in study.fields:
        q = rows.read(f'common-fields/field-{i:02}.json')
        for k in rows.STAT:
            design = q['designs'][k]
            values = design['mc']['users'][-q['U']:]
            for j, rate in enumerate(values):
                out.append(dict(record=i, profile=q['profile'], rician_db=q['db'], users=q['U'],
                                method=k, hotspot=j+1, receiver=17-q['U']+j, sample_mean=rate,
                                unit=rows.UNIT, below_1e_7=rate < 1.e-7))
    return rows.write_table(out)


def assemble(run, out):
    study = run.study
    # Rebuild the conventional archive names from checked stage directories.
    # Do not link the new output files to anything in a prior workspace.
    for key in run.schedule['result']:
        run.validate(key)
        source = run.root / key
        for rel, checksum in inventory(source).items():
            path = out / rel
            path.parent.mkdir(parents=True, exist_ok=True)
            raw = bytes_of(source / rel)
            require(digest(raw) == checksum, 'Stage changed during export')
            with path.open('xb') as f:
                f.write(raw)
    logs = [load(out / 'timing' / f'users-{u}.json') for u in study.clocks]
    save(out / 'duration.json', dict(trials=logs, environment=measure.environment(), processor='Local CPU'))
    coverage = []
    for i in study.cases:
        q = load(out / 'transferred' / f'case-{i:02}.json')
        coverage.append(dict(case=i, panel=q['panel'], index=q['index'], n=q['n'],
                             **q['description'], **q['admission']))
    save(out / 'instant-admission.json', coverage)
    with locations(rows, HERE=out, N=study.draws):
        files = charts.make() if study.mode == 'full' else reduced(study, logs)
        files['statistical-users.csv'] = recipients(study)
    figures = out / 'figures'
    figures.mkdir()
    for name, text in files.items():
        if name.endswith('.svg'):
            text = local_labels(study, name, text)
        with (figures / name).open('xb') as f:
            f.write(text.encode('utf8'))
    case13 = load(out / 'common-limit-20.json')[0]
    report = dict(**asdict(study), complete_budget=study.mode == 'full',
                  instantaneous_settings=len(coverage), statistical_settings=len(study.fields),
                  statistical_gate_settings=18, case13_upper_linear=case13['bounds'][1]['upper'],
                  common_target_linear=load(out / 'common-guard.json')['common'],
                  measured_trials=sum(len(log['records']) for log in logs),
                  unresolved_phase_timers=sum(q['phase'] == 0 for log in logs for q in log['records']),
                  figures=sorted(name for name in files if name.endswith('.svg')),
                  tables=sorted(name for name in files if name.endswith('.csv')))
    save(out / 'summary.json', report)
