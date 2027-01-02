"""A standard-library reader for the full hotspot protocol and its output tree."""
import csv
from hashlib import sha256
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPLICA = HERE.parent
HOT = REPLICA.parent
ROOT = HOT.parents[1]
PARENT = (
    'channel read_legacy instant_solver transfer screen physical_sweep instant_study '
    'phase_design joint alternating instant_replay trust_phase measure shared_model '
    'shared_study protected_frontier optimize uplink read_moments corrected_rows '
    'corrected_figures plots'
).split()
MODEL = 'origins/hotspot/replicate/instant-inputs.json'
TESTS = 'origins/hotspot/replicate/test_replicate.py'
BOUND = (
    MODEL,
    *(f'origins/hotspot/{s}.py' for s in PARENT),
    *(f'origins/hotspot/replicate/{s}.py' for s in ('run', 'run_store', 'fresh_models', 'fresh_report')),
    'strict/validation/hotspot-fig10-grid-20261229/grid_math.py',
    'strict/hotspot-satcom/fig10_independent.py',
)
FULL = dict(mode='full', draws=1000, starts=50, evaluation=1000, repetitions=3)
CSV_COUNTS = dict(zip((f'fig{i:02}.csv' for i in range(2, 11)),
                      (484, 36, 72, 606, 36, 1212, 102, 42, 108), strict=True))
CSV_COUNTS.update({'statistical-pairs.csv': 57, 'instant-pairs.csv': 108, 'statistical-users.csv': 207})
SVGS = [f'fig{i:02}.svg' for i in range(2, 11)]
CHARTS = [f'figures/{f}' for f in (*CSV_COUNTS, *SVGS)]
LOCAL = {'figures/fig03.csv', 'figures/fig03.svg'}
DERIVED = {'instant-admission.json', 'figures/statistical-users.csv'}
STAGES = {'admission': ('common-guard.json', *(f'common-limit-{d}.json' for d in (0, 10, 20)))}
for i in range(35):
    files = [f'transferred/case-{i:02}.json']
    if i in (5, 11):
        files.append(f'transferred/users-{i:02}.json')
    STAGES[f'instant-{i:02}'] = tuple(files)
for u in range(1, 7):
    STAGES[f'clock-{u}'] = (f'timing/users-{u}.json',)
for i in range(19):
    STAGES[f'field-{i:02}'] = (f'common-fields/field-{i:02}.json',)
DATA = tuple(name for group in STAGES.values() for name in group)
FILES = (*DATA, *CHARTS, 'instant-admission.json')
STAGES['result'] = (*FILES, 'duration.json', 'summary.json')


def need(ok, what):
    if not ok:
        raise ValueError(what)


def source_files():
    return {key: (ROOT / key).read_bytes() for key in (*BOUND, TESTS)}


def digest(raw):
    return sha256(raw).hexdigest()


def save_new(path, raw):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('xb') as stream:
        stream.write(raw)


def export(folder):
    raw = source_files()
    need(len(raw) == 30 and sum(k.endswith('.py') for k in raw) == 29, 'source count')
    folder.mkdir(parents=True)
    for name, data in raw.items():
        save_new(folder / name, data)


def source_hashes():
    return {k: digest(v.replace(b'\r\n', b'\n')) for k, v in source_files().items() if k != TESTS}


def wire(data):
    return (json.dumps(data, separators=(',', ':'), ensure_ascii=False, allow_nan=False)+'\n').encode()


def canonical(data):
    return json.dumps(data, separators=(',', ':'), sort_keys=True, allow_nan=False).encode()


def pretty(data):
    return (json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+'\n').encode()


def table(rows, rounded=False):
    stream = io.StringIO(newline='')
    fields = list(rows[0])
    writer = csv.DictWriter(stream, fields, lineterminator='\n')
    writer.writeheader()
    for row in rows:
        need(list(row) == fields, 'column order')
        writer.writerow({k: format(v, '.11g') if rounded and isinstance(v, float) else v
                         for k, v in row.items()})
    return stream.getvalue().encode()


def parse(raw):
    return list(csv.DictReader(io.StringIO(raw.decode('utf-8'))))


def requires(name):
    if name == 'result':
        return list(STAGES)[:-1]
    if name.startswith('clock-'):
        return [f'instant-{5+int(name[-1]):02}']
    if name.startswith('field-'):
        return ['admission']
    return []


def ordinary(path):
    need(path.is_file() and not path.is_symlink() and path.stat().st_nlink == 1, path.name)
    return path.read_bytes()


def completed(folder):
    """Read only the specified full run and current sources through all 62 checks."""
    manifest = json.loads(ordinary(folder / 'run.json'))
    spec = manifest['spec']
    need(spec['schema'] == 1 and spec['study'] == FULL, 'full run required')
    need(spec['inputs'] == source_hashes(), 'full run used different code or model input')
    key = digest(wire(manifest))
    done, records = {}, {}
    for name, filenames in STAGES.items():
        path = folder / name
        stamp = json.loads(ordinary(path / 'stage.json'))
        needed = {k: done[k] for k in requires(name)}
        need((stamp['stage'], stamp['run'], stamp['prerequisites']) == (name, key, needed),
             'unrelated stage ' + name)
        found = {p.relative_to(path).as_posix() for p in path.rglob('*') if p.is_file()}
        need(found == {'stage.json', *filenames} and set(stamp['files']) == set(filenames), name)
        for filename in filenames:
            raw = ordinary(path / filename)
            need(digest(raw) == stamp['files'][filename], 'changed stage ' + name)
            if name == 'result' and filename in DATA:
                need(records[filename] == raw, 'changed report copy ' + filename)
            records[filename] = raw
        done[name] = digest(wire(stamp))
    need(len(done) == 62 and len(records) == 90, 'incomplete run')
    report = json.loads(records['summary.json'])
    need(all(report[k] == v for k, v in FULL.items()) and report['complete_budget'], 'budget')
    need(report['figures'] == sorted(SVGS) and report['tables'] == sorted(CSV_COUNTS), 'report files')
    need((report['instantaneous_settings'], report['statistical_settings'],
          report['statistical_gate_settings'], report['measured_trials'],
          report['unresolved_phase_timers']) == (35, 19, 18, 36, 0), 'report counts')
    duration = json.loads(records['duration.json'])
    need(duration['trials'] == [json.loads(records[f'timing/users-{u}.json']) for u in range(1, 7)],
         'clock copies')
    return records, spec
