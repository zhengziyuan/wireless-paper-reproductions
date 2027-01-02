"""Verify the full 100 W solver entry and its comparisons, offline."""
import argparse
import json
import math
from pathlib import Path

from audit_rates import (check_clock_svg, clock_rows, coverage, examine, statistical_users,
                         verify_table)
from cold_data import (CHARTS, CSV_COUNTS, DERIVED, FILES, FULL, HERE, HOT, LOCAL, STAGES,
                       canonical, completed, digest, export, need, parse, pretty, requires,
                       save_new, source_hashes, table, wire)

FORMAT = 'hotspot-physical-full-v1'
COMPACT = ('comparison.csv', 'tables.csv', 'stages.csv', 'timing.csv', 'duration.json', 'fig03.csv',
           'fig03.svg', 'statistical-users.csv')


def reference(folder):
    """Open the publication only after a full new run has been checked."""
    raw = {p: (folder / p).read_bytes() for p in FILES
           if not p.startswith('timing/') and p not in DERIVED}
    raw['duration.json'] = (folder / 'duration.json').read_bytes()
    for log in json.loads(raw['duration.json'])['trials']:
        raw[f"timing/users-{log['users']}.json"] = wire(log)
    # These extra tables have underlying observations in the release.
    cases = [json.loads(raw[f'transferred/case-{i:02}.json']) for i in range(35)]
    fields = [json.loads(raw[f'common-fields/field-{i:02}.json']) for i in range(19)]
    raw['instant-admission.json'] = wire(coverage(cases))
    raw['figures/statistical-users.csv'] = table(statistical_users(fields), rounded=True)
    return raw


def category(name):
    if name in LOCAL:
        return 'new timing'
    if name in DERIVED:
        return 'reconstructed table'
    if name.startswith('transferred/case-'):
        return 'JSON except seconds'
    if name.startswith('timing/'):
        return 'run order and numerical output'
    if name in CHARTS:
        return 'file bytes'
    return 'JSON'


def content(name, raw):
    if not name.endswith('.json'):
        return raw
    q = json.loads(raw)
    if name.startswith('transferred/case-'):
        q.pop('seconds')
    if name.startswith('timing/'):
        for rec in q['records']:
            for k in ('total', 'phase', 'elapsed'):
                rec.pop(k)
    return canonical(q)


def fingerprints(bank):
    return {name: digest(content(name, bank[name])) for name in FILES}


def comparison(before, after):
    rows = []
    for name in FILES:
        status = ('timed' if name in LOCAL else
                  'same' if before[name] == after[name] else 'changed')
        rows.append(dict(item=name, check=category(name), status=status,
                         archived_sha256=before[name], recomputed_sha256=after[name]))
    return table(rows)


def stage_table(after):
    """Stage-level fingerprints use the same time exclusions as the individual rows."""
    rows = []
    for key, paths in STAGES.items():
        subset = {k: after[k] for k in paths if k in after}
        rows.append(dict(stage=key, prerequisites=len(requires(key)), output_files=len(paths),
                         checked_items=len(subset), sha256=digest(canonical(subset))))
    return table(rows)


def clock_comparison(reference_clock, recent_clock):
    rows = []
    for a, b in zip(clock_rows(reference_clock), clock_rows(recent_clock), strict=True):
        fields = ('users', 'method', 'component', 'unit', 'runs')
        need(all(a[k] == b[k] for k in fields), 'paired clock identity')
        rows.append(dict(**{k: a[k] for k in fields}, archived_mean=a['mean'], fresh_mean=b['mean'],
                         difference=b['mean']-a['mean'], archived_min=a['minimum'],
                         archived_max=a['maximum'], fresh_min=b['minimum'], fresh_max=b['maximum']))
    return table(rows, rounded=True)


def table_differences(archive, recent):
    """A printed-cell comparison. The hashes also cover the full-precision solver logs."""
    out = []
    for name, n in CSV_COUNTS.items():
        path = 'figures/'+name
        a, b = parse(archive[path]), parse(recent[path])
        need(len(a) == len(b) == n, name)
        changed, largest, key, text = 0, 0., '', 0
        for x, y in zip(a, b, strict=True):
            changed += int(x != y)
            for k in x:
                if x[k] == y[k]:
                    continue
                try:
                    difference = abs(float(x[k])-float(y[k]))
                except ValueError:
                    text += 1
                else:
                    if difference > largest:
                        largest, key = difference, k
        role = 'time' if path in LOCAL else 'derived' if path in DERIVED else 'publication'
        out.append(dict(file=name, reference=role, rows=n, changed_rows=changed,
                        changed_text_or_missing=text, max_printed_difference=largest, column=key))
    return table(out, rounded=True)


def result(rows):
    same = sum(r['status'] == 'same' for r in rows)
    timing = sum(r['status'] == 'timed' for r in rows)
    mismatches = [r['item'] for r in rows if r['status'] == 'changed']
    need(len(rows) == 88 and same+timing+len(mismatches) == len(rows), 'comparison coverage')
    return dict(exact_except_clocks=not mismatches, checked_stages=len(STAGES), matched=same,
                timed=timing, changed=mismatches, figures=9, tables=len(CSV_COUNTS),
                table_rows=sum(CSV_COUNTS.values()))


def measurements(run, archive):
    """Run-side diagnostics come first. Comparisons never change the chosen designs."""
    from signal_audit import replay
    fresh, spec = completed(run)
    checked = examine(fresh)
    independent = replay(fresh)
    after = fingerprints(fresh)
    report = json.loads(fresh['summary.json'])
    need(report['case13_upper_linear'] == checked['statistical']['case13_upper']
         and report['common_target_linear'] == checked['statistical']['common_target'], 'reported limits')
    old = reference(archive)
    original = examine(old)
    before = fingerprints(old)
    files = {'comparison.csv': comparison(before, after), 'stages.csv': stage_table(after),
             'tables.csv': table_differences(old, fresh),
             'timing.csv': clock_comparison(json.loads(old['duration.json']),
                                            json.loads(fresh['duration.json'])),
             'duration.json': fresh['duration.json'], 'fig03.csv': fresh['figures/fig03.csv'],
             'fig03.svg': fresh['figures/fig03.svg'],
             'statistical-users.csv': fresh['figures/statistical-users.csv']}
    outcome = result(parse(files['comparison.csv']))
    summary = dict(format=FORMAT, full_run=spec, generated=report, outcome=outcome,
                   recomputed=checked, archived=original, physical_replay=independent,
                   evidence={k: digest(v) for k, v in files.items()})
    files['summary.json'] = pretty(summary)
    return outcome, files


def diagnostics_equal(a, b):
    """Allow libm roundoff in derived checks. Stored rate and control digests stay exact."""
    if isinstance(a, dict):
        return (isinstance(b, dict) and a.keys() == b.keys()
                and all(diagnostics_equal(a[k], b[k]) for k in a))
    if isinstance(a, float):
        return math.isclose(a, b, rel_tol=1.e-13, abs_tol=1.e-12)
    return a == b


def quick(folder=HERE, archive=HOT):
    """Check the saved digests and all published series. No optimization here."""
    summary = json.loads((folder / 'summary.json').read_bytes())
    files = {name: (folder / name).read_bytes() for name in COMPACT}
    need(summary['format'] == FORMAT, 'check version')
    need(summary['evidence'] == {k: digest(v) for k, v in files.items()}, 'saved files')
    replay = summary['physical_replay']
    need((replay['instant_beams'], replay['fixed_beams'], replay['intervals'],
          replay['fixed_sum_samples']) == (420, 57, 54, 57000), 'independent beam coverage')
    need(max(replay[k] for k in ('max_instant_rate_error', 'max_fixed_sinr_error',
         'max_fixed_sample_error', 'max_fixed_user_mean_error')) < 1.e-6
         and replay['max_outage_error'] == 0., 'saved replay agreement')
    spec = summary['full_run']
    current=source_hashes()
    old=reference(archive)
    original='origins/hotspot/corrected_figures.py'
    if spec['inputs']!=current:
        # This is the original 62-stage record, before a caption-only change.
        # Check both snapshots and require byte equality outside that text.
        from runpy import run_path
        chart='figures/fig10.svg'
        audit=run_path(str(HOT/'captions.py'))
        need(digest((archive/'corrected_figures.py').read_bytes())==current[original],
             'reference and current plot code must agree')
        audit['check_caption'](chart,old[chart],archive)
        earlier=(HOT/'caption-history'/'corrected_figures.py').read_bytes()
        need(digest(earlier)=='9080e5a0029394cda58cbcc9018b196aa976f76c37c4eb09c2668b15e53d99bd',
             'unexpected revision of the archived renderer')
        current[original]=digest(earlier)
        old[chart]=(archive/'caption-history'/'fig10.svg').read_bytes()
        need(digest(old[chart])=='ccc7832f776e799a6f70276c5ad02d8d46f9609b66ab4e069547f534f1cbd5b8',
             'unexpected revision of the original plot')
    need(spec['study']==FULL and spec['inputs']==current,'model or source changes')
    checked = examine(old)
    need(diagnostics_equal(checked, summary['archived']), 'archived summaries')
    before = fingerprints(old)
    rows = parse(files['comparison.csv'])
    after = {r['item']: r['recomputed_sha256'] for r in rows}
    need(comparison(before, after) == files['comparison.csv'], 'comparison evidence')
    need(stage_table(after) == files['stages.csv'], 'stage evidence')
    for name in ('fig03.csv', 'fig03.svg', 'statistical-users.csv'):
        need(digest(files[name]) == after['figures/'+name], 'saved generated table or plot')
    clock = json.loads(files['duration.json'])
    need(clock_comparison(json.loads(old['duration.json']), clock) == files['timing.csv'],
         'fresh measurements')
    for u, log in enumerate(clock['trials'], 1):
        key = f'timing/users-{u}.json'
        need(digest(content(key, wire(log))) == after[key], 'clock numerical controls')
    times = clock_rows(clock)
    verify_table('fig03.csv', files['fig03.csv'], times)
    check_clock_svg(files['fig03.svg'], times)
    outcome = result(rows)
    need(outcome == summary['outcome'], 'summary counts')
    if outcome['exact_except_clocks']:
        need(diagnostics_equal(checked, summary['recomputed']), 'recomputed statistics')
        expected = dict(old)
        expected['figures/fig03.csv'] = files['fig03.csv']
        need(table_differences(old, expected) == files['tables.csv'], 'printed differences')
    return outcome


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument('--copy-code', type=Path, help='export solver code and the single model input')
    mode.add_argument('--run', type=Path, help='complete run directory containing run.json')
    mode.add_argument('--signals', action='store_true', help='independently re-evaluate archived beams')
    cli.add_argument('--reference', type=Path, default=HOT, help='published hotspot directory')
    cli.add_argument('--save', type=Path, help='new directory for the compact comparison files')
    args = cli.parse_args(argv)
    if args.save is not None and (args.run is None or args.save.exists()):
        cli.error('--save needs --run and a new path')
    if args.copy_code is not None:
        export(args.copy_code)
        print('Copied 29 Python files and one model input.')
        return 0
    if args.signals:
        from signal_audit import replay
        print(json.dumps(replay(reference(args.reference)), indent=2, allow_nan=False))
        return 0
    if args.run is not None:
        outcome, records = measurements(args.run, args.reference)
        if args.save is not None:
            args.save.mkdir(parents=True)
            for name, data in records.items():
                save_new(args.save / name, data)
    else:
        outcome = quick(archive=args.reference)
    print(json.dumps(outcome, indent=2, allow_nan=False))
    return 0 if outcome['exact_except_clocks'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
