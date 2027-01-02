"""Recompute cooperative Figures 2 to 12 with guarded dual normalizations."""
import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT/'regeneration'), str(ROOT/'propagation'), str(HERE)]
import rebuild as base

EXTRA = ('guarded/price_path.py', 'guarded/run_prices.py', 'guarded/check_prices.py')
SOURCES = (*base.SOURCES, *EXTRA)
AUX = ('endpoints.csv', 'skips.csv', 'witness.json', 'tests.json')
PROTOCOL = 'positive-lp-value-v1'
SKIPS = ('case', 'family', 'call', 'step', 'xi', 'eta', 'user_mass', 'resource_mass', 'stop', 'final_eta')


def extra_hashes():
    return base.fingerprints({name: (ROOT/name).read_bytes() for name in EXTRA})


def copy_code(dest):
    base.copy_sources(dest)
    (dest/'guarded').mkdir()
    for name in EXTRA:
        base.write_new(dest/name, (ROOT/name).read_bytes())


def table(rows, columns=None):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, columns or list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode('utf8')


def endpoints(states):
    rows = []
    for case, row in sorted(states.items()):
        data = row['methods']
        for name, p in sorted(data.items()):
            # PA points use the adaptive phases stored under a different method.
            phase = data['AP-AO']['angles'] if name.endswith('-PA') else p.get('angles')
            blob = base.encode([row['profile'], row['settings'], name, p, phase])
            rows.append(dict(case=case, scheme=name, minimum=min(p['sinr']),
                             total=math.fsum(math.log2(1.+v) for v in p['sinr']),
                             upper=p['upper'], gap=p['gap'], watts=max(p['power']),
                             gt=p['gt'], sha256=base.sha256(blob).hexdigest()))
    base.need(len(rows) == 1152, 'method coverage')
    return table(rows)


def generate():
    """Use only Python sources and in-memory data through the last drawn figure."""
    for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS',
                'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS'):
        os.environ[key] = '1'
    code = base.source_hashes()
    extra = extra_hashes()
    import numpy
    import scipy
    from wave_solve import banks, solve_one
    from wave_report import artifacts
    from price_path import Prices
    from check_prices import exercise

    for rel in SOURCES:
        module = sys.modules['__main__' if rel == EXTRA[1] and __name__ == '__main__'
                             else Path(rel).stem]
        base.need(Path(module.__file__).resolve() == ROOT/rel, rel)

    groups = {}
    with Prices().installed() as log:
        for group, book in banks().items():
            target = groups[group] = []
            for cfg, i in book.items():
                log.case = group[0].upper()+f'{i:03d}'
                target.append(solve_one(cfg, i, 'sphere'))
                if (i+1) % 12 == 0:
                    base.progress(group, i+1, len(book))
        states = base.index(groups)
        report = artifacts(base.Memory(groups), 'sphere')
        files = {k: value.encode('utf8') for k, value in report['plots'].items()}
        files['curves.csv'] = report['curves'].encode('utf8')
        base.need(set(files) == set(base.NAMES), 'generated products')
        labels = base.independently_check(states, files)
        audit = report['audit']
        base.need(log.steps == log.positive+len(log.skips), 'LP accounting')
        base.need(all(r['stop'] > r['step'] for r in log.skips), 'zero step resolved')

    # The historical failure probe deliberately runs outside the replacement context.
    extra_files = {'endpoints.csv': endpoints(states), 'skips.csv': table(log.skips, SKIPS),
                   'witness.json': base.pretty(log.witness),
                   'tests.json': base.pretty(exercise(log.witness))}
    base.need(base.source_hashes() == code and extra_hashes() == extra, 'source change')
    versions = dict(python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__)
    result = dict(format=base.FORMAT, versions=versions, sources=code, states=base.digests(states),
                  files=base.fingerprints(files), labels=labels, groups=audit['groups'],
                  figure_rows={str(k): v for k, v in audit['figure_counts'].items()})
    summary = dict(protocol=PROTOCOL, guarded_sources=extra, result=result, prices=log.stats(),
                   evidence=base.fingerprints(extra_files))
    return json.loads(base.encode(summary)), files, extra_files


def differences(a, b):
    def by_pair(data):
        rows = base.curves(data)
        out = {(row['case'], row['scheme']): row for row in rows}
        base.need(len(out) == len(rows) == 1152, 'unique pairs')
        return out
    after, before = by_pair(a), by_pair(b)
    return [dict(case=key[0], scheme=key[1], before=before.get(key), after=after.get(key))
            for key in sorted(after.keys() | before.keys()) if after.get(key) != before.get(key)]


def compare(summary, extra_files, reference, files=None):
    """Only this comparison stage reads the earlier figures or saved designs."""
    base.need(summary['protocol'] == PROTOCOL, 'guard protocol')
    base.need(base.fingerprints(extra_files) == summary['evidence'], 'auxiliary evidence')
    out = base.compare(summary['result'], reference, files)
    groups = {k: [r for page in sorted((reference/'sphere/states').glob(k+'-*.json'))
                  for r in json.loads(page.read_bytes())] for k in base.SIZES}
    diff = differences(extra_files['endpoints.csv'], endpoints(base.index(groups)))
    extra = base.differences(summary['guarded_sources'], extra_hashes())
    out['sources'] += len(EXTRA)
    out['changed_sources'] += extra
    out.update(endpoints=1152, identical_endpoints=1152-len(diff), endpoint_differences=diff,
               exact=out['exact'] and not diff and not extra)
    return out


def verify(folder=HERE, reference=base.PROP, read_outputs=False):
    from check_prices import exercise
    summary = json.loads((folder/'summary.json').read_bytes())
    extra = {k: (folder/k).read_bytes() for k in AUX}
    skips = base.curves(extra['skips.csv'])
    stats = summary['prices']
    base.need(len(skips) == stats['zero'] and
              stats['iterations'] == stats['positive']+len(skips), 'counts')
    for v in skips:
        base.need(float(v['eta']) == 0. and float(v['final_eta']) > 0. and
                  1 <= int(v['step']) < int(v['stop']) <= 20, 'skipped LP step')
    witness = json.loads(extra['witness.json'])
    probe = exercise(witness)
    if witness is not None:
        first = next(v for v in skips if int(v['call']) == witness['call'] and
                     int(v['step']) == witness['step'])
        base.need(first['case'] == witness['case'] and float(first['xi']) == witness['target'],
                  'witness matches event')
    recorded = json.loads(extra['tests.json'])
    base.need(probe['tests'] == recorded['tests'], 'regression checks')
    fresh = {k: (folder/k).read_bytes() for k in base.NAMES} if read_outputs else None
    return compare(summary, extra, reference, fresh)


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    operation = cli.add_mutually_exclusive_group(required=True)
    operation.add_argument('--out', type=Path, help='write a new run directory')
    operation.add_argument('--copy-code', type=Path, help='copy 21 Python sources to a new directory')
    cli.add_argument('--standalone', action='store_true', help='omit reference comparison')
    opt = cli.parse_args(argv)
    if opt.copy_code:
        copy_code(opt.copy_code)
        return 0
    if opt.out.exists():
        cli.error('please use a new output path')
    summary, files, extra = generate()
    base.save(opt.out, summary, files)
    for key, raw in extra.items():
        base.write_new(opt.out/key, raw)
    if opt.standalone:
        print(json.dumps(summary['prices'], indent=2, allow_nan=False))
        return 0
    result = compare(summary, extra, base.PROP, files)
    base.write_new(opt.out/'comparison.json', base.pretty(result))
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result['exact'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
