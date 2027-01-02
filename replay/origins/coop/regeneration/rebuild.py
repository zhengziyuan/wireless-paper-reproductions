"""Regenerate cooperative satellite Figures 2 to 12 from Python sources alone."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
import math
import os
from pathlib import Path
import sys
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PROP = ROOT / 'propagation'
SOURCES = tuple(name+'.py' for name in (
    'geometry moments power angles experiment replay joint sweep grouped_time '
    'updated/clean_model updated/clean_table updated/clean_timing updated/panels '
    'propagation/propagate propagation/wave_solve propagation/wave_prices '
    'propagation/wave_report regeneration/rebuild').split())
FIGURES = tuple(range(2, 13))
COUNTS = (128, 152, 96, 96, 72, 72, 120, 120, 120, 240, 144)
SIZES = {'multi': 120, 'single': 96}
NAMES = ('curves.csv', *(f'figure-{f:02d}.svg' for f in FIGURES))
FORMAT = 'sphere-from-geometry-v1'


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def fingerprints(files):
    return {key: sha256(data).hexdigest() for key, data in files.items()}


def source_hashes():
    return fingerprints({key: (ROOT/key).read_bytes() for key in SOURCES})


def copy_sources(folder):
    """Export only executable sources, retaining the relative import paths."""
    folder.mkdir(parents=True)
    for name in SOURCES:
        dest = folder/name
        dest.parent.mkdir(exist_ok=True)
        with dest.open('xb') as fp:
            fp.write((ROOT/name).read_bytes())


def encode(value):
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(',', ':')).encode('utf8')


def index(groups):
    """Canonical fingerprints include all controls, prices and stop records."""
    need(set(groups) == set(SIZES), 'configuration groups')
    states = {}
    for group, n in SIZES.items():
        entries = groups[group]
        need([r['id'] for r in entries] == list(range(n)), 'case order')
        for row in entries:
            case = group[0].upper()+f"{row['id']:03d}"
            need(row['profile'] == 'sphere' and row['attempts'] == 3 and
                 len(row['methods']) == (8 if group == 'multi' else 2), case)
            states[case] = row
    return states


def digests(states):
    return {case: sha256(encode(row)).hexdigest() for case, row in states.items()}


class Memory:
    """Provide only the two freshly solved groups to wave_report.artifacts."""

    def __init__(self, groups, parts=()):
        self.groups = groups
        self.parts = parts

    def __truediv__(self, key):
        return Memory(self.groups, self.parts+(key,))

    def glob(self, pattern):
        need(self.parts == ('sphere', 'states'), 'unexpected report input')
        group, = [s for s in SIZES if pattern == s+'-*.json']
        return [self/group]

    def read_bytes(self):
        group = self.parts[-1]
        need(self.parts == ('sphere', 'states', group) and group in SIZES, 'memory group')
        return encode(self.groups[group])


def curves(data):
    return list(csv.DictReader(io.StringIO(data.decode('utf8'))))


def independently_check(states, files):
    """Reconstruct plotted values and SVG point labels from the six ratios."""
    rows = curves(files['curves.csv'])
    need(Counter(int(r['figure']) for r in rows) == dict(zip(FIGURES, COUNTS)), 'figure sizes')
    expected = {f: [] for f in FIGURES}
    seen = set()
    for row in rows:
        case, name = row['case'], row['scheme']
        f = int(row['figure'])
        tag = (case, name, f)
        need(tag not in seen, 'one series entry per case in a figure')
        seen.add(tag)
        point = states[case]['methods'][name]
        z = point['sinr']
        need(len(z) == 6 and min(z) > 0. and point['certified'], 'fixed-phase power check')
        low = min(z)
        total = math.fsum(math.log2(1.+s) for s in z)
        y = total if f == 12 else low
        numeric = dict(minimum=low, sum_rate=total, value=y, fixed_upper=point['upper'],
                       relative_gap=point['gap'], max_power=max(point['power']), gt=point['gt'])
        numeric.update({f'sinr_{j}': value for j, value in enumerate(z, 1)})
        need(all(row[k] == format(value, '.14g') for k, value in numeric.items()), tag)
        # The bottom-right strategy panel repeats the three leading RIS curves.
        repeats = 2 if f <= 10 and name in ('AP-AO', 'MR-S-TS', 'MR-TTS-TS') else 1
        expected[f].extend([(format(float(row['x']), 'g'), format(y, '.7g'))]*repeats)
    need(len({k[:2] for k in seen}) == 1152, 'all endpoints plotted')
    counts = {}
    for f in FIGURES:
        root = ElementTree.fromstring(files[f'figure-{f:02d}.svg'])
        titles = root.findall('.//{*}g/{*}title')
        found = [tuple(t.text.rsplit(' · ', 2)[1:]) for t in titles]
        need(Counter(found) == Counter(expected[f]), f'point labels in Figure {f}')
        counts[str(f)] = len(found)
    return counts


def generate(progress=None):
    """No saved phases, tables, graphics, or summary enter this function."""
    code = source_hashes()
    sys.path.insert(0, str(PROP))
    from wave_solve import banks, solve_one
    from wave_report import artifacts
    import numpy
    import scipy

    # Detect an unrelated module with the same short import name.
    for rel in SOURCES[:-1]:
        module = sys.modules[Path(rel).stem]
        need(Path(module.__file__).resolve() == ROOT/rel, rel)
    groups = {}
    for group, book in banks().items():
        target = groups[group] = []
        for cfg, i in book.items():
            target.append(solve_one(cfg, i, 'sphere'))
            if progress is not None and ((i+1) % 12 == 0 or i+1 == len(book)):
                progress(group, i+1, len(book))
    states = index(groups)
    report = artifacts(Memory(groups), 'sphere')
    files = {k: value.encode('utf8') for k, value in report['plots'].items()}
    files['curves.csv'] = report['curves'].encode('utf8')
    need(set(files) == set(NAMES), 'generated products')
    audit = report['audit']
    labels = independently_check(states, files)
    need(source_hashes() == code, 'source change during computation')
    versions = dict(python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__)
    evidence = dict(format=FORMAT, versions=versions, sources=code, states=digests(states),
                    files=fingerprints(files), labels=labels, groups=audit['groups'],
                    figure_rows={str(k): v for k, v in audit['figure_counts'].items()})
    # Only signatures, metadata and the output documents leave this stage.
    return json.loads(encode(evidence)), files


def differences(left, right):
    return sorted(key for key in left.keys() | right.keys() if left.get(key) != right.get(key))


def csv_differences(new, old):
    """Report absolute discrepancies without using tolerance to claim equality."""
    def keyed(raw):
        data = curves(raw)
        by_key = {(r['figure'], r['case'], r['scheme']): r for r in data}
        need(len(by_key) == len(data), 'duplicate curve key')
        return by_key
    a, b = keyed(new), keyed(old)
    keys = a.keys() & b.keys()
    unequal, numeric = [], {}
    for key in sorted(keys):
        if a[key] == b[key]:
            continue
        unequal.append(key)
        for col in differences(a[key], b[key]):
            try:
                x, y = float(a[key][col]), float(b[key][col])
            except (KeyError, TypeError, ValueError):
                continue
            if math.isfinite(x) and math.isfinite(y):
                numeric[col] = max(numeric.get(col, 0.), abs(x-y))
    return dict(changed=len(unequal), changed_examples=unequal[:6],
                missing=len(b.keys()-keys), added=len(a.keys()-keys), max_absolute=numeric)


def compare(summary, reference, fresh=None):
    """Read the released archive only after generation, or in explicit quick mode."""
    need(summary['format'] == FORMAT, 'format')
    groups = {k: [r for page in sorted((reference/'sphere/states').glob(k+'-*.json'))
                  for r in json.loads(page.read_bytes())] for k in SIZES}
    reference_states = index(groups)
    files = {name: (reference/name).read_bytes() for name in NAMES}
    if fresh is not None:
        need(fingerprints(fresh) == summary['files'], 'changed generated files')
    states = differences(digests(reference_states), summary['states'])
    products = differences(fingerprints(files), summary['files'])
    scripts = differences(source_hashes(), summary['sources'])
    # Check the metadata against the archived controls in the matching case.
    if not states and not products:
        need(summary['labels'] == independently_check(reference_states, files), 'marker counts')
        need(summary['figure_rows'] == dict(zip(map(str, FIGURES), COUNTS)), 'series coverage')
        for key, entries in groups.items():
            stats = summary['groups'][key]
            methods = [p for row in entries for p in row['methods'].values()]
            trials = [t for p in methods for t in p.get('control', {}).get('trials', [])]
            need(stats['settings'] == len(entries) and stats['endpoints'] == len(methods)
                 and stats['starts'] == len(trials) and not stats['uncertified_power']
                 and stats['max_gap'] == max(p['gap'] for p in methods), key)
            controls = [(row['id'], method, p['control']) for row in entries
                        for method, p in row['methods'].items() if 'control' in p]
            misses = [[i, m, t['seed']] for i, m, c in controls for t in c['trials'] if not t['ok']]
            skipped = [[i, m] for i, m, c in controls if not c['trials'][c['winner']]['ok']]
            need(sorted(stats['missed_starts']) == sorted(misses) and
                 sorted(stats['unresolved_selections']) == sorted(skipped), 'stopping diagnostics')
    result = dict(exact=not (states or products or scripts),
                  settings=len(reference_states), files=len(files), sources=len(SOURCES),
                  changed_settings=states, changed_files=products, changed_sources=scripts)
    if fresh is not None and 'curves.csv' in products:
        result['csv'] = csv_differences(fresh['curves.csv'], files['curves.csv'])
    return result


def write_new(path, data):
    with path.open('xb') as fp:
        fp.write(data)


def pretty(value):
    return (json.dumps(value, allow_nan=False, indent=2)+'\n').encode('utf8')


def save(folder, summary, files):
    folder.mkdir(parents=True)
    for name in NAMES:
        write_new(folder/name, files[name])
    write_new(folder/'summary.json', pretty(summary))


def progress(group, done, total):
    print(f'{group} {done}/{total}', file=sys.stderr, flush=True)


def main(args=None):
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument('--quick', action='store_true', help='check the published run without solving')
    mode.add_argument('--copy-code', type=Path, help='export the Python sources only, then exit')
    mode.add_argument('--standalone', action='store_true', help='omit all archive access')
    mode.add_argument('--check-run', type=Path, help='compare a previous output directory')
    cli.add_argument('--out', type=Path, help='new directory for regenerated files and digests')
    cli.add_argument('--reference', type=Path, help='alternative propagation directory for comparison')
    opt = cli.parse_args(args)
    if opt.out and (opt.quick or opt.check_run or opt.copy_code or opt.out.exists()):
        cli.error('--out needs a new path and a fresh solve')
    if opt.reference and (opt.standalone or opt.copy_code):
        cli.error('unused --reference')
    if opt.copy_code:
        copy_sources(opt.copy_code)
        print(f'Copied {len(SOURCES)} Python sources.')
        return 0
    if opt.quick or opt.check_run:
        root = opt.check_run or HERE
        summary = json.loads((root/'summary.json').read_bytes())
        files = {name: (root/name).read_bytes() for name in NAMES} if opt.check_run else None
    else:
        # Set thread counts before importing the numerical libraries.
        for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS',
                    'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS'):
            os.environ[key] = '1'
        summary, files = generate(progress)
        if opt.out:
            save(opt.out, summary, files)
        if opt.standalone:
            print(pretty(summary).decode('utf8'), end='')
            return 0
    result = compare(summary, opt.reference or PROP, files)
    result['mode'] = 'quick' if opt.quick else 'check-run' if opt.check_run else 'fresh'
    if opt.out:
        write_new(opt.out/'comparison.json', pretty(result))
    print(pretty(result).decode('utf8'), end='')
    return 0 if result['exact'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
