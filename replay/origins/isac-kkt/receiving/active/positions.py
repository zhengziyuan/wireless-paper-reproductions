"""Recover the accepted no-surface controls, not the initial local proposals.

The released CSV files are just beam and BS-angle checkpoints. With original
selected-*.mat batches from the public replay, --selected reconstructs them.
An immutable compressed MAT workspace is not needed for the public checks.
"""
import argparse
import csv
import io
import json
from pathlib import Path
import sys

import numpy as np

BASE = Path(__file__).resolve().parent
RECV = BASE.parent
JOINT = RECV.parent
sys.path.insert(0, str(RECV))
from scope import load, source, layout, load_bank, need, near
from transfer import pool
from gather import prep

PS = layout()[0][:390]
IDS = tuple(i for i, p in enumerate(PS) if p.bs > 0 and p.ris is None)
need(len(IDS) == 65 and not any(PS[i].rear for i in IDS), 'no-surface subset')


def rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def read(path):
    return json.loads(path.read_bytes())


def stage_tables():
    yield 1, RECV, [a for p in sorted((RECV / 'exchange').glob('changed-*.csv'))
                    for a in rows(p)]
    for group, offset in [('rounds', 100), ('final', 200)]:
        folder = RECV / group
        report = read(folder / 'assessment.json')
        for number in range(1, report['rounds'] + 1):
            step = folder / f'round-{number:02d}'
            yield offset + number, step, rows(step / 'updates.csv')


def references(with_updates=False):
    """Replay the published replacement ledger. No channel optimization here."""
    table = {(i, j): (0, row)
             for i in IDS for j, row in enumerate(source(i), 1)}
    changes = {}
    for code, folder, records in stage_tables():
        seen = set()
        targets = [r for r in records if int(r['id']) in IDS]
        if with_updates and targets:
            if code == 1:
                bank = pool(RECV)
            else:
                parts = sorted(folder.glob('trial-*.json'))
                need(parts == [folder / f'trial-{j:03d}.json' for j in range(len(parts))],
                     'ordered trials')
                bank = [('round', q) for p in parts for q in read(p)]
        for r in targets:
            key = i, seed = int(r['id']), int(r['seed'])
            need(key not in seen and key in table, 'unique draw per stage')
            seen.add(key)
            prev = table[key][1]
            for field in ('rate', 'nmse', 'utility'):
                near(float(r[field]), float(prev[field]) + float(r['change_' + field]), 1.e-8)
            origin = int(r['origin'])
            need(PS[i].contains(PS[origin]), 'compatible array, users, limits and protocol')
            ratio = PS[i].power / PS[origin].power
            near(float(r['scale']), ratio, 1.e-13)
            table[key] = code, r
            if with_updates:
                kind, item = bank[int(r['label'])]
                need((kind, item['id'], item['seed']) == (r['kind'], origin, seed),
                     'trial identity and paired channel')
                _, (w, _, a) = prep(item) if kind == 'extra' else load(item)
                need(np.all(a[3:] == 0.), 'disabled surface has no rotation')
                changes[key] = (w * np.sqrt(ratio), a[:3])
    summary = rows(RECV / 'final' / 'summary.csv')
    for i in IDS:
        s = summary[i]
        need(int(s['id']) == i, 'matched final id')
        for field in ('rate', 'nmse', 'utility'):
            v = [float(table[i, j][1][field]) for j in range(1, 101)]
            near(float(s['final_' + field]), float(np.mean(v)), 1.e-12)
    return table, changes


def file_name(i):
    return f'controls/bs-{i:03d}.csv'


def header(p):
    return ['seed', 'stage', 'source', 'ratio', 'x', 'y', 'z'] + [
        f'{name}{j}' for name in ('real', 'imag') for j in range(p.m * (p.m + p.k))]


def provenance(i, code, row):
    origin = int(row['source' if code == 0 else 'origin'])
    need(PS[i].contains(PS[origin]), 'final source')
    return (int(row['seed']), code, origin, PS[i].power / PS[origin].power)


def snapshot(paths):
    """Start with the selected controls, then overwrite by last accepted update."""
    table, changes = references(True)
    selected = load_bank(paths)
    files = {}
    for i in IDS:
        p = PS[i]
        entry = selected[3000 + i]
        need(entry['id'] == 6000 + i and np.array_equal(entry['config'], p.vector()),
             'selected configuration')
        need(np.array_equal(entry['records'][:, 0], np.arange(1, 101)),
             'selected channel order')
        f = io.StringIO()
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header(p))
        for j in range(1, 101):
            stage, ref = table[i, j]
            if stage:
                w, a = changes[i, j]
            else:
                w = entry['w'][j-1]
                angle = entry['angle'][j-1]
                need(np.all(angle[3:] == 0.), 'fixed inactive angles')
                a = angle[:3]
            need(w.shape == (p.m, p.m + p.k) and a.shape == (3,), 'beam and pose')
            writer.writerow([*provenance(i, stage, ref), *a.tolist(),
                             *w.real.ravel().tolist(), *w.imag.ravel().tolist()])
        files[file_name(i)] = f.getvalue()
    return files


def controls(i, root, table):
    """Restore a row-major complex matrix and a three-angle pose per channel."""
    p = PS[i]
    file = root / file_name(i)
    with file.open(encoding='utf-8', newline='') as f:
        need(next(csv.reader(f)) == header(p), 'beam column labels')
    a = np.loadtxt(file, delimiter=',', skiprows=1)
    need(a.shape == (100, len(header(p))) and np.isfinite(a).all(), '100 finite rows')
    labels = np.array([provenance(i, *table[i, j]) for j in range(1, 101)])
    need(np.array_equal(a[:, :3], labels[:, :3])
         and np.max(np.abs(a[:, 3] - labels[:, 3])) < 1.e-13, 'stage and source labels')
    parts = a[:, 7:].reshape(100, 2, p.m, p.m+p.k)
    w = parts[:, 0] + 1j * parts[:, 1]
    r = np.zeros((100, 6))
    r[:, :3] = a[:, 4:7]
    # The unused unit phases and disabled pose never enter the field.
    state = w, np.ones((100, 36), complex), r
    return p.active(np.arange(1, 101)), state


def replay(root):
    """Cross-check the physical score of each checkpoint with the last promotion."""
    table = references()[0]
    worst = {}
    count = {}
    for i in IDS:
        x, states = controls(i, root, table)
        d = x.diagnostics(*states)
        need(max(np.max(d[k]) for k in ('box', 'power_error', 'modulus')) < 1.e-9,
             'pose, power and modulus')
        for j in range(1, 101):
            code, ref = table[i, j]
            count[str(code)] = count.get(str(code), 0) + 1
            for k in ('rate', 'nmse', 'utility', 'inv', 'overlap'):
                v, saved = float(d[k][j-1]), float(ref[k])
                err = abs(v - saved)
                if k in ('inv', 'overlap'):
                    need(saved > 0. and v > 0., 'positive profile')
                    err /= saved
                    need(err < 2.e-6, 'relative profile agreement')
                else:
                    need(err < 1.e-8, 'score agreement')
                worst[k] = max(worst.get(k, 0.), err)
    return dict(settings=len(IDS), states=len(table), stage=count, errors=worst)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--selected', type=Path, help='folder with selected-*.mat batches')
    parser.add_argument('--output', type=Path, help='new folder for controls/bs-*.csv')
    args = parser.parse_args()
    if bool(args.selected) != bool(args.output):
        parser.error('supply both --selected and --output, or neither')
    if args.selected:
        files = snapshot(sorted(args.selected.glob('selected-*.mat')))
        args.output.mkdir(parents=True)
        for name, body in files.items():
            f = args.output / name
            f.parent.mkdir(exist_ok=True)
            with f.open('xb') as stream:
                stream.write(body.encode('utf-8'))
    print(json.dumps(replay(args.output or BASE), indent=2))
