"""Read-only parameter index for the cooperative satellite figures.

Standard library only. The replay package is data: no study module is imported,
no solver is run, and no curve ordinate is used to infer an input.
"""
from __future__ import annotations

import argparse
import ast
import csv
import io
import json
import math
from collections import Counter
from decimal import Decimal as D
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
DEFAULT_REPLAY = HERE.parents[1] / 'replay'
PAPER = 'cooperative-satcom'
NOISE = D('1.380649e-23') * D('235.3') * D('1e8')
METHODS = ('AP-NoRIS', 'MR-S-NoRIS', 'MR-TTS-NoRIS', 'AP-AO',
           'MR-S-PA', 'MR-TTS-PA', 'MR-S-TS', 'MR-TTS-TS')
ARCH = ('AP-AO', 'MR-TTS-TS')
OPT = ('AP-AO', 'MR-S-TS', 'MR-TTS-TS')
TIMED = ('AP-NoRIS', 'AP-AO', 'MR-S-PA', 'MR-TTS-PA', 'MR-S-TS', 'MR-TTS-TS')
JOINT = dict(zip(OPT, ('AP-Joint', 'MR-S-Joint', 'MR-TTS-Joint')))
PANELS = ('propagation', 'spherical', 'spherical/pool/finish')
COUNTS = (128, 152, 96, 96, 72, 72, 120, 120, 120, 240, 144, 48)
AXES = {
    2: ('per_leo_power', 'dBW'), 3: ('per_leo_power', 'dBW'),
    4: ('aggregate_gt', 'noise_ratio'), 5: ('aggregate_gt', 'noise_ratio'),
    6: ('subsurfaces_per_RIS', 'count'), 7: ('subsurfaces_per_RIS', 'count'),
    8: ('RIS_user_K', 'dB'), 9: ('RIS_user_K', 'dB'), 10: ('RIS_user_K', 'dB'),
    11: ('aggregate_gt', 'noise_ratio'), 12: ('aggregate_gt', 'noise_ratio')
}


def require(ok, label):
    if not ok:
        raise ValueError(label)


def json_data(path):
    return json.loads(path.read_bytes())


def table(path):
    with path.open(encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames),
                'missing or duplicate headings in ' + path.name)
        for row in reader:
            require(None not in row and None not in row.values(), 'malformed CSV row')
            yield reader.line_num, row


def inspect_sources(root):
    """Match selected expressions in the parsed syntax trees, without eval."""
    tests = {
        'geometry.py': (
            'EARTH = 6378000.', 'WAVE = .025', 'NOISE = 1.380649e-23 * 235.3 * 100e6',
            'USERS = ((-2,102),(-2,100),(0,100),(0,102),(2,102),(2,100))',
            'leo_db: float = 20.', 'ground_db: float = 10.', 'power: float = 50.',
            'limit: float = .06', 'cells: int = 25', 'single: float = 0.',
            'return (6,8) if self.single else (4,4)', 'q = .5 / WAVE'),
        'propagation/propagate.py': (
            'latitudes = (cfg.single,) if cfg.single else (-2.5, 0., 2.5)',
            'location(x,100.,550_000.)', 'location(0,100.,36_000_000.)',
            'location(x,y+.001)', 'offsets(-unit(p),[1,0,0],cfg.antenna_shape,.25)',
            "offsets(unit(u-p),[0,0,1],(5,cfg.cells//5),1.,profile=='center')"),
        'propagation/wave_report.py': ('COUNTS=' + repr(COUNTS[:-1]),),
        'propagation/wave_clocks.py': ("LANES = ('signed_one', 'sphere_one', 'sphere_three')",),
        'moments.py': (
            'b,c,geo=10.**(cfg.leo_db/10),10.**(cfg.ground_db/10),1000.',
            'ru = 0. if direct_only else .02**2 * 10'),
        'sweep.py': ('METHODS = ' + repr(METHODS), 'POWER = ' + repr(METHODS[:3])),
        'updated/clean_model.py': (
            'base=Setup(signed=True)', 'ARCH = ' + repr(ARCH), 'SEEDS=3', 'return (4,12)',
            '((2,20,15),(3,0,18))', 'range(high+1)',
            'replace(base,leo_db=leo,ground_db=leo,power=10**(dbw/10))',
            '((20,4),(0,5))', 'range(1,13)', 'range(5,46,5)', '((0,8),(10,9),(20,10))',
            'range(-12,31,3)', 'replace(base,leo_db=leo,limit=j/100)',
            'replace(lead,power=150.,single=lat)', '(1.25,2.5)', 'lat == 1.25'),
        'angles.py': ('ANGLE_TOL=1e-6', 'ANGLE_CAP=3000', 'AO_TOL=1e-5', 'AO_CAP=100',
                      'np.random.default_rng([3460068,seed])', 'mu >= .001', 'mu *= .5'),
        'power.py': ('TOL=2e-7',),
        'grouped_time.py': ('GROUPS=5', 'MIN_SECONDS=.5'),
        'updated/clean_timing.py': ('first=Setup(signed=True,leo_db=10,ground_db=10)',
                                    'replace(first,cells=15)', 'replace(first,single=1.25,power=150.)'),
        'clock9/timing9.py': ('replace(x,ground_db=9.)',),
    }
    for name, snippets in tests.items():
        tree = ast.parse((root / name).read_text(encoding='utf-8'))
        nodes = {ast.dump(n) for n in ast.walk(tree)}
        for snippet in snippets:
            query = ast.parse(snippet).body[0]
            if isinstance(query, ast.Expr):
                query = query.value
            require(ast.dump(query) in nodes, f'{name}: review setting {snippet}')


def catalog(root):
    """Recover per-method initialization metadata from the primary, not joint, runs."""
    states = {}
    misses = []
    attempted = endpoints = 0
    for prefix, name, count in [('M', 'multi', 120), ('S', 'single', 96)]:
        for page in sorted((root/'propagation/sphere/states').glob(name+'-*.json')):
            for state in json_data(page):
                code = f"{prefix}{state['id']:03d}"
                require(code not in states and state['profile'] == 'sphere' and
                        state['attempts'] == 3 and state['settings']['signed'] is True, code)
                records = state['methods']
                require(set(records) == set(METHODS if prefix == 'M' else ARCH), code)
                for scheme, record in records.items():
                    endpoints += 1
                    require(record['certified'] is True and len(record['sinr']) == 6, code)
                    require(('control' in record) == (scheme in OPT), code)
                    if scheme not in OPT:
                        continue
                    control = record['control']
                    trials = control['trials']
                    require([s['seed'] for s in trials] == [0, 1, 2] and
                            control['winner'] in (0, 1, 2), 'phase starts: ' + code)
                    attempted += len(trials)
                    misses.extend((code, scheme, z['seed']) for z in trials if not z['ok'])
                states[code] = state
        require({k for k in states if k.startswith(prefix)} ==
                {f'{prefix}{j:03d}' for j in range(count)}, 'bank: ' + name)
    require((endpoints, attempted) == (1152, 1656), 'deduplicated budget')
    require(set(misses) == {('M006', 'AP-AO', j) for j in range(3)} |
            {('S079', 'AP-AO', 1), ('S086', 'AP-AO', 0)}, 'changed first-pass status')
    return states


def axis_values(f):
    if f in (2, 3):
        return range(16 if f == 2 else 19)
    if f in (4, 5, 11, 12):
        return [D(j)/100 for j in range(1, 13)]
    return range(5, 46, 5) if f in (6, 7) else range(-12, 31, 3)


def variants(f):
    """Satellite K, latitude (zero is the constellation sentinel), rows, columns."""
    if f <= 10:
        yield (20, 0, 20, 0, 20, 0, 0, 10, 20)[f-2], 0, 4, 4
    else:
        for leo in (0, 20):
            yield leo, 0, 4, 4
            for lat in ([1.25, 2.5] if f == 11 else [1.25]):
                yield leo, lat, 6, 8
                yield leo, lat, 4, 12


def required_keys():
    return {(f, x, leo, lat, h, w, method) for f in AXES for x in axis_values(f)
            for leo, lat, h, w in variants(f) for method in (METHODS if f < 11 else ARCH)}


def metadata(f, x, cfg, code, method, source):
    """Expose nominal budgets. Do not substitute achieved power or interference."""
    lat = cfg['single']
    sats = 1 if lat else 3
    h, w = ((4, 12) if 'antenna_rows' in cfg else (6, 8)) if lat else (4, 4)
    require(('antenna_rows' not in cfg or (lat and cfg['antenna_rows'] == 4)) and
            cfg['signed'] is True and cfg['cells'] % 5 == 0, code)
    limit = D(str(cfg['limit']))
    p = D(str(cfg['power']))
    timing = f == 13
    direct = method.endswith('-NoRIS')
    pa = method.endswith('-PA')
    axis, unit = ('', 'ms/call') if timing else AXES[f]
    metric = 'time' if timing else ('sum_bit/s/Hz' if f == 12 else 'min_SINR_linear')
    starts = (1 if timing else 3) if method in OPT else 0
    initial = ('absent' if direct else 'AP-AO' if pa else
               'aligned' if timing else 'aligned+uniform1+uniform2')
    return dict(paper=PAPER, figure=f, x_field=axis, x=x, x_unit=unit, metric=metric,
                case=code, solve_index='' if timing else (120 if lat else 0)+int(code[1:]),
                method=method, users=6, users_basis='confirmed' if f in (4, 5) else 'extended',
                leo_count=sats, leo_lat_deg=str(lat) if lat else '[-2.5 0 2.5]',
                tx_rows=h, tx_cols=w, per_leo_W=p, total_cap_W=sats*p,
                limit_over_noise=limit, noise_W=NOISE, gt_cap_W=limit*NOISE,
                leo_K_dB=cfg['leo_db'], ris_user_K_dB=cfg['ground_db'], geo_K_dB=30,
                ris_rows=5, ris_cols=cfg['cells']//5, cells_per_RIS=cfg['cells'],
                active_RIS=0 if direct else 6, phase_input=initial, phase_trials=starts,
                trials_ok='', winner0='', price_rounds='', group_min_ms='', group_max_ms='',
                calls='', source=source)


def curve_rows(root, bank):
    expected = required_keys()
    files = [table(root/panel/'curves.csv') for panel in PANELS]
    ids, used, grouped = {}, set(), set()
    for records in zip(*files, strict=True):
        line, row = records[0]
        f, x, code, method = int(row['figure']), D(row['x']), row['case'], row['scheme']
        for (number, alt), panel in zip(records, PANELS, strict=True):
            other = JOINT.get(method, method) if panel == PANELS[-1] else method
            keys = ('figure', 'x', 'case', 'layout', 'rows', 'columns', 'latitude',
                    'cells', 'leo_db', 'ground_db', 'watts', 'limit')
            require(number == line and all(alt[k] == row[k] for k in keys)
                    and alt['scheme'] == other, f'{panel}: inputs at row {line}')
        cfg = bank[code]['settings']
        rec = bank[code]['methods'][method]
        leo, lat = cfg['leo_db'], cfg['single']
        h, w = int(row['rows']), int(row['columns'])
        signature = (f, x, leo, lat, h, w, method)
        require(signature in expected, f'unexpected or duplicated {signature}')
        expected.remove(signature)
        v = metadata(f, row['x'], cfg, code, method, f'propagation/curves.csv#L{line}')
        require((v['tx_rows'], v['tx_cols']) == (h, w) and
                row['layout'] == ('SST' if lat else 'MSC'), 'antenna layout: ' + code)
        for name, value in (('leo_db', leo), ('ground_db', cfg['ground_db']),
                            ('latitude', lat), ('limit', cfg['limit']), ('cells', cfg['cells'])):
            require(D(row[name]) == D(str(value)), f'{code}: state vs {name}')
        require(math.isclose(float(row['watts']), cfg['power'], rel_tol=1e-12), code)
        if f in (2, 3):
            require(math.isclose(cfg['power']**10, 10**int(x), rel_tol=1e-12),
                    'power is per satellite in dBW')
        else:
            require(cfg['power'] == (150 if lat else 50), code)
        require(v['limit_over_noise'] == (x if f in (4, 5, 11, 12) else D('0.06')),
                'GT noise ratio')
        require(cfg['cells'] == (x if f in (6, 7) else 25), 'subsurface count')
        expected_k = leo if f in (2, 3) else x if f in (8, 9, 10) else 10
        require(cfg['ground_db'] == expected_k, 'RIS-to-user K: ' + code)
        grouped.add((f, code))
        identity = tuple(sorted(cfg.items()))
        require(ids.setdefault(identity, code) == code, 'duplicate physical configuration')
        used.add((code, method))
        if method in OPT:
            control = rec['control']
            v.update(trials_ok=sum(t['ok'] for t in control['trials']), winner0=control['winner'])
        v['price_rounds'] = rec.get('price_correction', {}).get('rounds', 0)
        require(v['price_rounds'] == (14 if (code, method) == ('M006', 'AP-AO') else 0),
                'fixed-angle correction')
        yield v
    require(not expected and set(ids.values()) == set(bank) and len(used) == 1152 and
            len(grouped) == 314 and all((11, k) in grouped for f, k in grouped if f == 12),
            'incomplete physical or method coverage')


def timer_rows(root):
    path = root/'clock9'
    data = json_data(path/'clocks.json')
    require(set(data['batches']) == {'signed_one', 'sphere_one', 'sphere_three'} and
            all(data['workers'].get(k+'_NUM_THREADS') == '1' for k in ('OMP', 'OPENBLAS', 'MKL')),
            'timing environment')
    expected = {(ctrl, j, method) for ctrl in data['batches'] for j in range(4) for method in TIMED}
    total = 0
    for n, row in table(path/'clock-summary.csv'):
        ctrl, j, method = row['control'], int(row['layout']), row['scheme']
        signature = ctrl, j, method
        require(signature in expected, f'duplicate or missing clock: {signature}')
        expected.remove(signature)
        log = data['batches'][ctrl]
        require((log['repeats'], log['target'], log['warmups'], len(log['layouts'])) ==
                (5, 0.5, 1, 4), 'five groups after warm-up')
        layout = log['layouts'][j]
        cfg = layout['settings']
        cell = layout['methods'][method]
        groups = cell['groups']
        require(len(groups) == 5 and all(g['calls'] > 0 and
                min(g['cpu_s'], g['wall_s']) >= .5 for g in groups), 'short clock group')
        calls = sum(g['calls'] for g in groups)
        require(calls == int(row['calls']), 'clock call count')
        total += calls
        require((cfg['leo_db'], cfg['ground_db'], cfg['limit'], cfg['cells']) ==
                (10, 9, .06, 15 if j == 1 else 25), 'timing caption')
        for clock in ('wall', 'cpu'):
            millis = [1000*g[clock+'_s']/g['calls'] for g in groups]
            for name, op in [('min', min), ('median', median), ('max', max)]:
                require(math.isclose(op(millis), float(row[f'{clock}_{name}_ms']), rel_tol=1e-12),
                        'per-call milliseconds')
            if ctrl != 'sphere_one':
                continue
            v = metadata(13, row[clock+'_median_ms'], cfg, f'T{j}', method,
                         f'clock9/clock-summary.csv#L{n}')
            v.update(x_field=clock+'_median', group_min_ms=row[clock+'_min_ms'],
                     group_max_ms=row[clock+'_max_ms'], calls=calls)
            require((cfg['single'], cfg['power'], v['tx_rows'], v['tx_cols']) ==
                    ((0, 50, 4, 4), (0, 50, 4, 4), (1.25, 150, 6, 8), (1.25, 150, 4, 12))[j],
                    'timing layout')
            yield v
    require(not expected and total == 92391, 'clock protocol coverage')


def collect(replay: Path):
    root = Path(replay)/'origins/coop'
    inspect_sources(root)
    bank = catalog(root)
    rows = [*curve_rows(root, bank), *timer_rows(root)]
    counts = Counter(row['figure'] for row in rows)
    require(counts == dict(zip(range(2, 14), COUNTS, strict=True)), 'panel row counts')
    for panel in PANELS:
        for f in AXES:
            require((root/panel/f'figure-{f:02d}.svg').is_file(), f'missing panel {f} in {panel}')
    require((root/'clock9/figure-13.svg').is_file(), 'missing benchmark chart')
    return rows


def render(rows):
    require(bool(rows), 'empty selection')
    stream = io.StringIO()
    w = csv.DictWriter(stream, list(rows[0]), lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue()


def verify_table(rows, path):
    expected = render(rows).splitlines()
    found = path.read_text(encoding='utf-8').splitlines()
    require(len(found) == len(expected), 'settings.csv length')
    for j, (a, b) in enumerate(zip(expected, found, strict=True), 1):
        require(a == b, f'settings.csv line {j}')


def check(replay: Path = DEFAULT_REPLAY):
    """Cross-check the public archive and all rows of the shipped CSV."""
    rows = collect(replay)
    verify_table(rows, HERE/'settings.csv')
    return {'paper': PAPER, 'rows': len(rows), 'by_figure': dict(Counter(r['figure'] for r in rows))}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--replay', type=Path, default=DEFAULT_REPLAY)
    cli.add_argument('--figure', type=int, choices=range(2, 14))
    cli.add_argument('--case', help='M000 to M119, S000 to S095, or T0 to T3')
    cli.add_argument('--x', type=D, help='exact displayed input, or timing median in ms')
    cli.add_argument('--method', choices=METHODS)
    cli.add_argument('--dump', action='store_true', help='print extracted CSV without reading settings.csv')
    opt = cli.parse_args()
    criteria = {k: v for k, v in vars(opt).items() if k in ('case', 'method', 'figure', 'x')
                and v is not None}
    if not criteria and not opt.dump:
        print(json.dumps(check(opt.replay)))
        return
    rows = collect(opt.replay)
    if not opt.dump:
        verify_table(rows, HERE/'settings.csv')
    out = [r for r in rows if all((D(r[k]) if k == 'x' else r[k]) == v
                                  for k, v in criteria.items())]
    if not out:
        cli.error('no matching row')
    print(render(out), end='')


if __name__ == '__main__':
    main()
