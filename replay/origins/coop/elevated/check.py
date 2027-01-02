"""Offline verification, minimal solver export and post-solve comparisons."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path

from height_tables import (TAGS, MULTI, SINGLE, need, table, json_bytes, rate, summary, verify_grid)

HERE = Path(__file__).resolve().parent
COOP = HERE.parent
CONTROL = COOP/'mount'
SOURCES = [s+'.py' for s in (
    'geometry moments power angles experiment replay joint sweep updated/clean_model '
    'propagation/propagate propagation/wave_solve propagation/wave_prices guarded/price_path '
    'mount/pointing mount/solve_mounts mount/stage_prices elevated/earth_model elevated/price_balance elevated/deploy'
).split()]
FOLDERS = tuple(f'cases-{a:03d}-{a+20:03d}.json' for a in range(0, 120, 20))
REPORTS = ('sites.csv', 'performance.csv', 'height-effects.csv', 'architecture.csv', 'summary.json')
SCHEMA = 'elevated-ris-1'


def read(path):
    return json.loads(path.read_bytes())


def digest(data):
    return sha256(data).hexdigest()


def source_hashes():
    return {f: digest((COOP/f).read_bytes().replace(b'\r\n', b'\n')) for f in SOURCES}


def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()


def save(folder, name, data):
    path = folder/name
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('xb') as stream:
        stream.write(data)


def export(path):
    path.mkdir(parents=True)
    for file in SOURCES:
        save(path, file, (COOP/file).read_bytes())


def collect(folder=HERE, archived=False):
    site = read(folder/'geometry.json')
    hashes = {'geometry.json': digest(encode(site))}
    bank = {}
    for tag in TAGS:
        source = CONTROL if tag == 'tilted' and archived else folder
        paths = source/'states'/tag
        need({f.name for f in paths.glob('*.json')} == set(FOLDERS), 'group set for '+tag)
        bank[tag] = []
        for name in FOLDERS:
            piece = read(paths/name)
            need(len(piece) == 20, 'group size')
            hashes[tag+'/'+name] = digest(encode(piece))
            bank[tag].extend(piece)
        for i, row in enumerate(bank[tag]):
            verify_grid(row, i, tag)
    return site, bank, hashes


def deep(site, banks):
    from deploy import geometry, cases, dense
    current = json.loads(encode(geometry()))
    expected = dict(site)
    # Direct evaluation of the GEO carrier can turn final bits of range into
    # several microradians. Restrict this allowance to the phase diagnostic.
    a, b = current.pop('phase_controls'), expected.pop('phase_controls')
    u, v = current.pop('B_vs_A'), expected.pop('B_vs_A')
    need(close(a, b, 1.e-5) and close(u, v, 1.e-5) and close(expected, current, 1.e-7),
         'reconstructed geometry')
    grid = cases()
    worst = max(dense(row, grid[i]) for tag in TAGS for i, row in enumerate(banks[tag]))
    return dict(endpoint_count=1152, largest_dense_error=worst)


def report_files(site, bank, matlab, nominal):
    need(nominal['profile'] == 'tilted', 'native control')
    return summary(site, dict(matlab, tilted=nominal), bank)


def close(a, b, tol=1.e-12):
    if isinstance(a, dict):
        return (isinstance(b, dict) and a.keys() == b.keys()
                and all(close(v, b[k], tol) for k, v in a.items()))
    if isinstance(a, list):
        return (isinstance(b, list) and len(a) == len(b)
                and all(close(x, y, tol) for x, y in zip(a, b)))
    if isinstance(a, float):
        return math.isclose(a, b, rel_tol=0., abs_tol=tol)
    return a == b


def same_table(original, rebuilt):
    if original == rebuilt:
        return True
    # Protect text and category changes while permitting final-bit libm variation.
    rows = lambda x: list(csv.reader(StringIO(x.decode('utf8'))))
    a, b = rows(original), rows(rebuilt)
    if len(a) != len(b):
        return False
    for left, right in zip(a, b):
        if len(left) != len(right):
            return False
        for x, y in zip(left, right):
            if x == y:
                continue
            try:
                if not math.isclose(float(x), float(y), rel_tol=5.e-12, abs_tol=1.e-11):
                    return False
            except ValueError:
                return False
    return True


def verify(physical=False):
    proof = read(HERE/'verification.json')
    need(proof['schema'] == SCHEMA and proof['sources'] == source_hashes(), 'solver source digest')
    for tag, ref in [('power', 28./3.), ('protection', 4.), ('both', 9.)]:
        rec = proof['price_controls'][tag]
        need(rec['target'] == ref and rec['lower']-1.e-9 <= ref <= rec['upper']+1.e-9 and
             abs(rec['lower']-ref) < 2.e-8 and
             (rec['trials'] > 2 if tag == 'both' else rec['trials'] in (1, 2)), 'analytic test')
    site, bank, hashes = collect(archived=True)
    need(proof['control_identical'] and hashes == proof['first'] == proof['independent'],
         'independent solution records')
    matlab = read(HERE/'native.json')
    before = read(CONTROL/'native/tilted.json')
    need(digest(encode(matlab)) == proof['matlab'] and
         digest(encode(before)) == proof['control_matlab'], 'native records')
    need(digest((HERE/'check_heights.m').read_bytes().replace(b'\r\n', b'\n')) ==
         proof['native_source'], 'MATLAB source')
    data = report_files(site, bank, matlab, before)
    for file in REPORTS:
        archived = (HERE/file).read_bytes().replace(b'\r\n', b'\n')
        need(digest(archived) == proof['reports'][file], 'stored report '+file)
        ok = (close(json.loads(archived), json.loads(data[file]), 1.e-10)
              if file.endswith('.json') else same_table(archived, data[file]))
        need(ok, 'rebuilt report '+file)
    res = dict(new_cases=240, new_endpoints=768, control_cases=120, control_endpoints=384,
               height_pairs=1152, architecture_pairs=576, matched_groups=len(hashes)-1)
    if physical:
        res.update(deep(site, bank))
    return res


def compare(run, destination=None, physical=False):
    """A run is read in full before any archived output is opened."""
    site, new, newer = collect(run)
    extra = deep(site, new) if physical else {}
    _, old, older = collect(archived=True)
    changes = [k for k, v in newer.items() if v != older[k]]
    points = []
    for tag in TAGS:
        for a, b in zip(new[tag], old[tag], strict=True):
            need(a['settings'] == b['settings'], 'match settings')
            for method in SINGLE if a['settings']['single'] else MULTI:
                x, y = a['methods'][method], b['methods'][method]
                delta = max(abs(v-w) for v, w in zip(x['sinr'], y['sinr'], strict=True))
                points.append(dict(profile=tag, case=a['key'], method=method,
                    identical=int(encode(x) == encode(y)), minimum_new=min(x['sinr']),
                    minimum_reference=min(y['sinr']), rate_new=rate(x['sinr']),
                    rate_reference=rate(y['sinr']), max_user_sinr_change=delta))
    result = dict(exact=not changes, changed_files=changes, endpoints=len(points),
                  identical_endpoints=sum(k['identical'] for k in points),
                  maximum_user_change=max(k['max_user_sinr_change'] for k in points), **extra)
    # A stored cross-language error margin is meaningful only for the
    # exact states and geometry on which it was measured.
    regenerated = {}
    if not changes:
        regenerated = report_files(site, new, read(HERE/'native.json'), read(CONTROL/'native/tilted.json'))
        for name, data in regenerated.items():
            ref = (HERE/name).read_bytes()
            ok = (close(json.loads(data), json.loads(ref), 1.e-10)
                  if name.endswith('.json') else same_table(data, ref))
            need(ok, 'recomputed report '+name)
    result['rebuilt_tables'] = sum(k.endswith('.csv') for k in regenerated)
    if destination is not None:
        destination.mkdir(parents=True)
        for name, data in regenerated.items():
            save(destination, name, data)
        save(destination, 'differences.csv', table(points))
        save(destination, 'comparison.json', json_bytes(dict(result=result, run=newer, reference=older)))
    return result


def price_tests():
    """Closed-form controls with only one, then both resource limits active.

    Synthetic units, no covariance and two orthogonal users. No design state
    from the physical study is used. See GEOMETRY.zh.md for the exact values.
    """
    from types import SimpleNamespace
    from deploy import Problem
    from moments import State
    from price_balance import balanced
    import numpy as np

    out = {}
    for tag, cap, reference in [('power', 22., 28./3.), ('protection', 7., 4.), ('both', 16., 9.)]:
        cfg = SimpleNamespace(power=14., limit=cap)
        ch = SimpleNamespace(cfg=cfg, j=1, u=2, n=3, identity=np.eye(3), rank=0.,
                             cov=np.zeros((1, 2, 3, 3)), white=np.zeros((1, 2)),
                             a=np.zeros((1, 2, 3)), psi=np.diag([3., 1., 1.])[None, ...],
                             t=np.array([[np.sqrt(2.), 0., 0.]]), tv=np.ones(1))
        state = SimpleNamespace(ch=ch, offset=np.ones(2),
                                h=np.array([[[1., 1., 0.], [0., 0., 1.]]]))
        state.active = lambda beam: State.active(state, beam)
        result, trace = balanced(Problem(state))
        r = float(result['rho'][0])
        need(result['certified'] and result['value']-1.e-9 <= reference <= result['upper']+1.e-9
             and abs(result['value']-reference) <= 2.e-8, 'analytic resource case '+tag)
        need(r == 0. if tag == 'power' else r == 1. if tag == 'protection' else
             (0. < r < 1. and len(trace) > 2), 'active resource '+tag)
        out[tag] = dict(target=reference, lower=result['value'], upper=result['upper'],
                        trials=len(trace), gt_weight=r)
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--test-prices', action='store_true', help='three analytic AP controls')
    modes.add_argument('--copy-code', type=Path, help='export the minimal Python solver tree')
    modes.add_argument('--run', type=Path, help='complete new tree from deploy.py')
    parser.add_argument('--dense', action='store_true', help='rebuild channels and all endpoint moments')
    parser.add_argument('--save', type=Path, help='new directory for the per-endpoint comparison')
    args = parser.parse_args(argv)
    if args.save is not None and (args.run is None or args.save.exists()):
        parser.error('--save requires --run and a new directory')
    if args.test_prices:
        print(json.dumps(price_tests(), indent=2, allow_nan=False))
        return 0
    if args.copy_code is not None:
        export(args.copy_code)
        print('Exported', len(SOURCES), 'Python files, no data files')
        return 0
    result = (compare(args.run, args.save, args.dense) if args.run is not None else verify(args.dense))
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result.get('exact', True) else 1


if __name__ == '__main__':
    raise SystemExit(main())
