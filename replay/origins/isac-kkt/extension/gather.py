"""Isolate non-grazing misses in the *local* coupled-Newton solutions."""
import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT / 'selected'))
from grazing import complex_bank, mask
from rolling import coordinates, decode, MEASURES, core_metrics, layout, check_geometry, need
from newton_phase import FLOOR, TOL
from horizon import CUT

GRAZING = 1.e-7
NEAR_FLOOR = 2. * FLOOR
RESIDUALS = MEASURES[-3:]
GROUP_SIZE = 40


def read(path):
    return json.loads(path.read_bytes())


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('xb') as f:
        f.write((json.dumps(data, separators=(',', ':'), allow_nan=False) + '\n').encode())


def buckets(rows):
    return [rows[i:i + GROUP_SIZE] for i in range(0, len(rows), GROUP_SIZE)]


def states(folder=HERE, which='before'):
    paths = sorted((folder / 'states').glob(which+'-*.json'))
    need(paths and paths == [folder / 'states' / f'{which}-{i:02d}.json' for i in range(len(paths))],
         'state packet order')
    return [row for path in paths for row in read(path)]


def category(d):
    if d['overlap'] <= NEAR_FLOOR:
        return 'floor'
    if d['minimum_cosine'] <= CUT:
        return 'near'
    return 'ordinary'


def rows(root=PARENT):
    """Read all local diagnostics, excluding the subsequent per-draw selection."""
    out = []
    counts = Counter()
    box = Counter()
    eligible = Counter()
    for i in range(390):
        q = read((root / 'results' if root==PARENT else root) / f'run-{i:03d}.json')
        table = list(csv.DictReader(io.StringIO(q['csv'])))
        need(len(table) == 100 and q['report']['id'] == i, 'local diagnostics')
        for j, a in enumerate(table, 1):
            need((int(a['id']), int(a['seed'])) == (i,j), 'configuration and draw')
            d = {k:float(a[k]) for k in (*MEASURES[1:], 'minimum_cosine')}
            need(np.isfinite(list(d.values())).all(), 'finite local diagnostics')
            ok = max(d[k] for k in RESIDUALS) <= TOL
            need(ok == (a['reason'] == 'residual'), 'stop flag matches full residual')
            grazing = d['minimum_cosine'] <= GRAZING
            counts[a['reason']] += 1
            box[('grazing_' if grazing else 'clear_') + ('pass' if ok else 'miss')] += 1
            if ok or grazing:
                continue
            group = category(d)
            eligible[(group, a['reason'], layout()[0][i].b)] += 1
            out.append(dict(id=i, seed=j, reason=a['reason'], group=group,
                            steps=int(a['steps']), reference=d))
    return out, dict(threshold=TOL, grazing=GRAZING, nearby=CUT, floor=FLOOR,
                     near_floor=NEAR_FLOOR, total=sum(counts.values()), eligible=len(out),
                     original=dict(counts), intersections=dict(box),
                     by_group=[dict(group=g, reason=r, exponent=b, n=n)
                               for (g,r,b),n in sorted(eligible.items())])


def prep(item):
    point = layout()[0][item['id']]
    need(np.array_equal(item['config'], point.vector()), 'configuration vector')
    x = point.active([item['seed']])
    state = decode(item['state'], point.m)
    need([z.shape for z in state] == [(point.m, point.m+point.k), (36,), (6,)], 'state shapes')
    return x, state


def physical(x, state):
    arrays = [z[None] for z in state]
    d = core_metrics(x.seed,x.diagnostics(*arrays))
    check_geometry(d)
    c = mask(x.channels(arrays[2]))[0]
    q = {k:float(d[k][0]) for k in MEASURES[1:]}
    q.update(minimum_cosine=float(np.min(abs(c))))
    need(q['overlap'] > FLOOR and q['inv'] > 0., 'strict positive overlap')
    return q


def verify_initial(initial, root=PARENT):
    wanted, scope = rows(root)
    need(len(wanted) == len(initial), 'eligible count')
    for ref, row in zip(wanted,initial,strict=True):
        need(all(ref[k] == row[k] for k in ('id','seed','group','reason','steps')), 'ordered scope')
        x, state = prep(row)
        d = physical(x,state)
        for k,a in ref['reference'].items():
            need(abs(a-d[k]) < (1.e-10 if k!='minimum_cosine' else 1.e-13)*max(1.,abs(a)),
                 ('archived metric',k,a,d[k]))
        need(category(d) == ref['group'] and d['minimum_cosine'] > GRAZING and
             max(d[k] for k in RESIDUALS) > TOL, 'actual initial classification')
    return scope


def collect(files,root=PARENT):
    bank = complex_bank(files)
    need(set(bank) == set(range(390)), 'complete original local states')
    requested, scope = rows(root)
    out = []
    for r in requested:
        i,j = r['id'],r['seed']
        out.append(dict(id=i, seed=j, reason=r['reason'], steps=r['steps'], group=r['group'],
                        config=layout()[0][i].vector(), state=coordinates(bank[i][j-1])))
    need(verify_initial(out,root) == scope, 'initial classification')
    return scope,out


def save(folder, scope, initial):
    folder.mkdir(parents=True)
    write(folder/'scope.json',scope)
    for i,chunk in enumerate(buckets(initial)):
        write(folder/'states'/f'before-{i:02d}.json',chunk)


if __name__ == '__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--bank',type=Path,help='fresh run-000.json ... and angular-000.mat ...')
    cli.add_argument('--out',type=Path,help='new folder for the fresh start set')
    p=cli.parse_args()
    if p.bank:
        need(p.out is not None,'fresh output folder')
        scope,before=collect(sorted(p.bank.glob('angular-*.mat')),p.bank)
        save(p.out,scope,before)
        print(scope)
    else:
        need(p.out is None,'--bank needed to extract')
        scope=verify_initial(states())
        need(scope==read(HERE/'scope.json'),'public initial scope')
        print(scope)
