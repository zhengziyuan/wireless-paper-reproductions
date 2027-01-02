"""Rebuild the final rotatable-array ISAC selection and figures.

Run as python -B -m regeneration.rebuild from the isac-kkt directory.
--smoke ID ... uses a restricted candidate set and never emits main plots.
For a complete run give --output NEW_FOLDER. The distributed input records
can be replaced by freshly generated primary, extended and local banks.
Winner selection uses simulated states. The optional comparison with
an existing gallery is performed after all new figures have been drawn.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np

if __name__ == '__main__' and not __package__:
    raise SystemExit('From isac-kkt, run python -B -m regeneration.rebuild --help')

from joint_status import (ROOT, BASE, POLISH, layout, load, summarize, need,
                          read_grid, read_trials, load_signals, choose, sources,
                          same, check_geometry, MEASURES, METRICS, csv_data)
from joint_figures import artifacts
from rolling import decode, core_metrics, FIELDS
from newton_phase import FLOOR, TOL
from horizon import CUT
from experiments import KEYS, profile
from improve import ORDER as EXTENDED_ORDER
from model import TINY
from design import stable
from channels import DIMS, NOISE, N
from rescan import validate as verify_powers
from rescan_fields import load_bank
from transfer_audit import check_one
from records import transfer

ALL = tuple(range(390))
SEEDS = np.arange(1, 101)
CONFIG = ['BS_x', 'BS_y', 'users', 'b', 'dBm', 'rho', 'BS_deg',
          'RIS_deg_minus_one_if_absent', 'historical_rear']


def unique(items):
    result = dict(items)
    need(len(items) == len(result), 'duplicate JSON field')
    return result


def invalid(value):
    raise ValueError('invalid JSON number ' + value)


def read(file):
    return json.loads(file.read_bytes(), object_pairs_hook=unique, parse_constant=invalid)


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def write(file, value):
    if not isinstance(value, str):
        value = json.dumps(value, allow_nan=False, indent=2, ensure_ascii=False) + '\n'
    file.parent.mkdir(exist_ok=True, parents=True)
    with file.open('x', encoding='utf8', newline='\n') as f:
        f.write(value)


def rows(file):
    with file.open(encoding='utf8', newline='') as f:
        data = csv.DictReader(f)
        need(data.fieldnames and len(data.fieldnames) == len(set(data.fieldnames)),
             'CSV header ' + file.name)
        result = list(data)
    need(all(None not in row and None not in row.values() for row in result),
         'CSV width ' + file.name)
    return result


def protocol(primary):
    """Verify hardware, axes, solver settings and the actual channel inputs."""
    settings, labels = layout()
    spec = read(ROOT/'protocol.json')
    fixed = dict(settings=390, draws=100, steps=140, tolerance=TOL, earlier_tolerance=.01,
                 minimum_positive_overlap=FLOOR, near_visibility=CUT)
    need(all(spec[k] == v for k, v in fixed.items()), 'joint protocol')
    plan = read(primary/'run.json')
    expected = dict(columns=list(KEYS), configuration_columns=CONFIG,
                    settings=[p.vector() for p in settings], profile=profile(),
                    axes=[list(name)+[i] for name, i in labels.items()])
    need(plan == expected and len(settings) == 450, 'primary study configuration')
    need(all(p.rear == (i >= 390) for i, p in enumerate(settings)), 'rear-side controls')
    need(abs(NOISE - .001) < 1.e-16 and N == 36, 'noise and surface size')
    # The draw tables are loaded from the implementation directory by Point.active.
    # A new primary output directory contains simulation results, not new channels.
    streams = read(BASE/'draws'/'summary.json')['streams']
    need(len(streams) == len(DIMS) and {(z['m'], z['k']) for z in streams} == set(DIMS),
         'channel dimension banks')
    for entry in streams:
        file = BASE/'draws'/f"m{entry['m']}k{entry['k']}.csv"
        need(digest(file) == entry['sha256'], 'channel bytes ' + file.name)
    return spec


def previous_bank(primary, extended):
    """Recover the actual incoming choices using the two requested output trees."""
    need(read(extended/'policy.json') == dict(settings=list(EXTENDED_ORDER),
                                              joint=profile()['joint']), 'transfer protocol')
    raw, chosen = read_grid(primary)
    trials = read_trials(extended)
    expected = {i for i in ALL if np.any(chosen[i]['source'] != i)}
    need(set(trials) == expected, 'first-transfer coverage')
    for i in sorted(expected):
        z = raw[i]
        before = dict(rate=z['rate'], nmse=z['nmse'],
                      utility=z['rate'] - layout()[0][i].rho*z['nmse'])
        check_one(i, trials[i], before, chosen, raw)
    prior, _, _ = choose(trials, load_signals(extended), chosen)
    need(sources(prior) == (extended/'rescan-sources.csv').read_text('utf8'),
         'incoming source choices')
    means = rows(extended/'rescan-settings.csv')
    need([int(r['id']) for r in means] == list(ALL), 'incoming summary coverage')
    for i, row in enumerate(means):
        need(float(row['rho']) == layout()[0][i].rho, 'incoming objective weight')
        for k in METRICS:
            same(prior[i][k].mean(), float(row[k]), 1.e-8)
    return prior


def locate(dirs, smoke):
    """Accept ordinary rolling.py folders and the distributed results folder."""
    found = {}
    for directory in dirs:
        found_here = sorted(directory.glob('run-*.json'))
        inside = sorted((directory/'results').glob('run-*.json'))
        need(bool(found_here) != bool(inside),
             'each source must contain one unambiguous set of run files')
        for file in found_here or inside:
            i = int(file.stem[4:])
            need(i in ALL and file.name == f'run-{i:03d}.json' and i not in found,
                 'invalid or repeated run ID ' + file.name)
            found[i] = file
    ids = ALL if smoke is None else tuple(sorted(smoke))
    need(ids and len(ids) == len(set(ids)) and set(ids) <= found.keys(),
         'missing or duplicated settings')
    return {i: found[i] for i in ids}


def evaluate(point, state, expected):
    """Re-evaluate all supplied complex arrays on the destination geometry."""
    w, phase, angles = state
    n = len(w)
    need(w.shape == (n, point.m, point.m+point.k) and phase.shape == (n, N)
         and angles.shape == (n, 6), 'complex-state shapes')
    x = point.active(SEEDS[:n])
    need(stable(x, x.channels(angles)).all(), 'unambiguous visibility at b=0')
    d = core_metrics(x.seed, x.diagnostics(w, phase, angles))
    check_geometry(d)
    for k in METRICS:
        same(d[k], expected[k][:n], 2.e-7)
    return x, d


def check_mat(file, i, data, power):
    """Optional complete physical replay of a fresh local MATLAB exchange."""
    p = layout()[0][i]
    bank = load_bank([file])
    need(set(bank) == {2000+i}, 'MAT setting ID')
    item = bank[2000+i]
    need(item['id'] == 5000+i and np.array_equal(np.ravel(item['config']), p.vector()),
         'MAT configuration')
    state = tuple(np.asarray(item[k]) for k in ('w', 'phase', 'angle'))
    need(len(state[0]) == 100, 'MAT realization count')
    x, d = evaluate(p, state, data)
    values = np.asarray(item['records'])
    need(values.shape == (100, len(MEASURES)) and np.array_equal(values[:, 0], SEEDS),
         'MAT labels')
    for j, k in enumerate(MEASURES):
        same(values[:, j], data[k], 2.e-8)
        same(d[k], data[k], 2.e-7)
    if power.size:
        w, phase, angles = state
        o = x.metrics(w, x.field(x.channels(angles), phase))
        same(np.column_stack((x.seed, o['signal'], o['interference']-NOISE)), power, 1.e-8)
    return state


def collect(inputs, previous, cap, inspect_mat):
    runs, signals, sample, matrices = {}, {}, {}, {}
    for i, file in inputs.items():
        obj = read(file)
        table = list(csv.reader(io.StringIO(obj['csv'])))
        need(len(table) == 101 and all(len(r) == len(FIELDS) for r in table),
             'one hundred complete channel rows')
        data, power = load(obj, i, cap, previous[i], witness=True)
        need(all(np.isfinite(data[k]).all() for k in MEASURES), 'finite measurements')
        need(np.all(data['cauchy'] <= data['steps']) and
             np.all(data['trials'] >= data['steps']), 'local work counts')
        need(np.min(np.stack([data[k] for k in ('box', 'modulus', 'power_error',
             'w_residual', 'phase_residual', 'rotation_residual', 'minimum_cosine')])) >= 0.,
             'nonnegative defects')
        if layout()[0][i].b == 0:
            need(np.all(data['minimum_cosine'] > 1.e-9), 'ambiguous b=0 endpoint')
        runs[i] = data
        sample[i] = obj['example']
        if power.size:
            signals[i] = power
        if inspect_mat:
            matrices[i] = check_mat(file.with_name(f'angular-{i:03d}.mat'), i, data, power)
    return (runs, signals, previous, sample), matrices


def eligible(t, s):
    # Equal antenna count alone is insufficient. A line and a rectangle
    # can have the same element count. Channels are paired within (M,K).
    compatible = (t.shape == s.shape and t.k == s.k and t.b == s.b and
                  not t.rear and not s.rear and t.bs >= s.bs and
                  ((t.ris is None and s.ris is None) or
                   (t.ris is not None and s.ris is not None and t.ris >= s.ris)))
    need(t.contains(s) == compatible, 'physical compatibility')
    return compatible


def choose_available(runs, powers):
    """Independently reconstruct the finite assignment, including small banks."""
    points = layout()[0]
    cells = {i:dict(seed=v['seed'], after_rate=v['rate']) for i, v in runs.items()}
    signals = verify_powers(cells, powers)
    result = {}
    for i, local in runs.items():
        t = points[i]
        src = np.full(100, i, dtype=int)
        source_inv = local['inv'].copy()
        scaled_overlap = local['overlap'].copy()
        rate, nmse, best = (local[k].copy() for k in ('rate', 'nmse', 'utility'))
        count = 0
        for j in sorted(runs):
            s = points[j]
            if not eligible(t, s):
                continue
            count += 1
            origin = runs[j]
            ratio = t.power/s.power
            r = origin['rate'] if t.dbm == s.dbm else transfer(signals[j], ratio)
            e = origin['nmse']
            v = r - t.rho*e
            take = (v > best) & (ratio*origin['overlap'] > FLOOR)
            src[take] = j
            source_inv[take] = origin['inv'][take]/ratio
            scaled_overlap[take] = ratio*origin['overlap'][take]
            rate[take], nmse[take], best[take] = r[take], e[take], v[take]
        same(best, rate-t.rho*nmse)
        need(np.all(scaled_overlap > FLOOR) and np.all(scaled_overlap/source_inv > TINY),
             'positive overlap and nondegenerate squared pattern at target power')
        need(count and np.all(best >= local['utility']-1.e-9), 'keep the local solution')
        result[i] = dict(source=src, rate=rate, nmse=nmse, utility=best, candidates=count,
                         inv=source_inv, overlap=scaled_overlap)
    return result


def physical_winners(winners, sample, matrices):
    """Reconstruct the selected beams at their actual destination powers."""
    points = layout()[0]
    n = 100 if matrices else 1
    checked, passed = 0, 0
    for i, result in winners.items():
        t = points[i]
        states = []
        for k, j in enumerate(result['source'][:n]):
            s = points[j]
            need(eligible(t, s), 'selected transfer')
            if matrices:
                w, phase, angle = (a[k] for a in matrices[j])
            else:
                w, phase, angle = decode(sample[j]['solution'], s.m)
            states.append((w*np.sqrt(t.power/s.power), phase, angle))
        _, d = evaluate(t, tuple(np.stack(q) for q in zip(*states, strict=True)), result)
        for key in ('inv', 'overlap'):
            same(d[key], result[key][:n], 2.e-7)
        checked += n
        err = np.maximum.reduce([d[k] for k in ('w_residual', 'phase_residual', 'rotation_residual')])
        passed += int((err <= TOL).sum())
    return dict(physical_selections=checked, ordinary_residual_passes=passed)


def chart_check(text, winners):
    """Independently check each plotted coordinate against the winner arrays."""
    slots = layout()[1]
    seen = set()
    for row in csv.DictReader(io.StringIO(text)):
        n = int(row['figure'])
        i = int(row['id'])
        tag, x, scheme = row['axis'], float(row['coordinate']), row['scheme']
        need(i == slots[tag, x, scheme] and int(row['channels']) == 100, 'axis assignment')
        if tag in ('power0', 'power2'):
            first = 2 if tag == 'power0' else 3
            need(n in (first, first+2, first+4), 'power panels')
            label = METRICS[(n-first)//2]
        elif tag == 'weights':
            need(n == 17 and 'None' not in scheme, 'RIS tradeoff curves')
            label = 'rate'
        else:
            start = {'array': 8, 'users': 11, 'range': 14}[tag]
            need(0 <= n-start < 3, 'sweep figures')
            label = METRICS[n-start]
        p = layout()[0][i]
        need(float(row['rho']) == p.rho and row['quantity'] == label, 'objective label')
        v = winners[i]
        for k in METRICS:
            same(float(row[k]), v[k].mean())
            same(float(row[k+'_se']), v[k].std(ddof=1)/10.)
        same(float(row['x']), v['nmse'].mean() if n == 17 else x)
        same(float(row['x_se']), v['nmse'].std(ddof=1)/10. if n == 17 else 0.)
        same(float(row['y']), v[label].mean())
        same(float(row['y_se']), v[label].std(ddof=1)/10.)
        key = n, x, scheme
        need(key not in seen, 'unique coordinates')
        seen.add(key)
    for n in range(2, 18):
        expected = 148 if n == 17 else 66 if n >= 14 else 30
        need(sum(k[0] == n for k in seen) == expected, 'per-figure point count')
    need(len(seen) == 706, 'complete gallery')


def comparison(out, ref):
    """Compare final outputs only. No input from ref enters reconstruction."""
    def ids(folder):
        a = np.loadtxt(folder/'selection.csv', delimiter=',', skiprows=1, dtype=int)
        need(a.shape == (390, 101) and np.array_equal(a[:, 0], ALL) and
             a[:, 1:].min() >= 0 and a[:, 1:].max() < 390, 'reference choices')
        return a[:, 1:]

    changed = ids(out) != ids(ref)
    current, earlier = [rows(d/'settings.csv') for d in (out, ref)]
    need(len(current) == len(earlier) == 390, 'comparison coverage')
    comparison_rows = []
    for i, (a, b) in enumerate(zip(current, earlier, strict=True)):
        need(int(a['id']) == int(b['id']) == i and float(a['rho']) == float(b['rho']),
             'matching comparison settings')
        row = dict(id=i, source_changes=int(changed[i].sum()))
        for k in METRICS:
            row[k+'_change'] = float(a[k])-float(b[k])
            need(np.isfinite(row[k+'_change']), 'finite comparison')
        row['local_pass_change'] = int(a['residual'])-int(b['residual'])
        comparison_rows.append(row)
    write(out/'differences.csv', csv_data(comparison_rows))
    delta = {k:max(abs(r[k+'_change']) for r in comparison_rows) for k in METRICS}
    tables = ['settings.csv', 'selection.csv', 'coordinates.csv', 'witnesses.csv']
    charts = [f'charts/joint-{n:02d}.svg' for n in range(2, 18)]
    different = [k for k in tables+charts if digest(out/k) != digest(ref/k)]
    return dict(changed_selections=int(changed.sum()), max_abs_mean_change=delta,
                byte_differences=different)


def files_for_smoke(winners, runs):
    data = []
    for i, w in winners.items():
        d = runs[i]
        data.append(dict(id=i, candidates=w['candidates'], channels=100,
                         changed=int((w['source'] != i).sum()),
                         local_pass=int((d['reason'] == 'residual').sum()),
                         local_utility=float(d['utility'].mean()),
                         **{k:float(w[k].mean()) for k in METRICS}))
    return {'smoke.csv':csv_data(data), 'smoke-selection.csv':sources(winners)}


def build(primary, extended, directories, out=None, smoke=None, inspect_mat=False, compare=None):
    inputs = locate(directories, smoke)
    if smoke is None:
        need(out is not None and tuple(inputs) == ALL, 'full output and settings')
    need(out is None or not out.exists(), 'choose a new output directory')
    need(compare is None or (not smoke and compare.is_dir()), 'comparison needs a full reference')
    spec = protocol(primary)
    previous = previous_bank(primary, extended)
    evidence, matrices = collect(inputs, previous, spec['steps'], inspect_mat)
    runs, signals, _, sample = evidence
    winners = choose_available(runs, signals)
    info = dict(scope='restricted' if smoke else 'full', settings=len(inputs),
                channels=100*len(inputs), checked_exchange=bool(inspect_mat),
                **physical_winners(winners, sample, matrices))
    info['local_residual_passes'] = sum(int((v['reason'] == 'residual').sum()) for v in runs.values())
    info['source_changes'] = sum(int((z['source'] != i).sum()) for i, z in winners.items())
    info['input_hashes'] = dict(plan=digest(primary/'run.json'),
                                incoming=digest(extended/'rescan-sources.csv'),
                                policy=digest(extended/'policy.json'),
                                channels=digest(BASE/'draws'/'summary.json'),
                                local={f'{i:03d}':digest(f) for i, f in inputs.items()})
    if smoke:
        data = files_for_smoke(winners, runs)
        if not out:
            print(data['smoke.csv'], end='')
            return info
    else:
        data = summarize(witness=True, with_native=False, evidence=evidence)
        need(data['selection.csv'] == sources(winners), 'independent per-draw agreement')
        need(data['audit.json']['tests'] == 100*sum(v['candidates'] for v in winners.values()),
             'number of compatible comparisons')
        data['protocol.json'] = spec
    out.mkdir(parents=True, exist_ok=False)
    for name, text in data.items():
        write(out/name, text)
    if not smoke:
        drawings = artifacts(out, primary)
        chart_check(drawings['coordinates.csv'], winners)
        for name, text in drawings.items():
            write(out/('charts' if name.endswith('.svg') else '')/name, text)
        if compare is not None:
            info['comparison'] = comparison(out, compare)
    write(out/'regeneration.json', info)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, action='append',
                        help='rolling.py result directory. Repeat for disjoint intervals')
    parser.add_argument('--primary', type=Path, help='output of the complete primary study')
    parser.add_argument('--extended', type=Path, help='matching refinement and rescan outputs')
    parser.add_argument('--output', type=Path, help='new folder, required unless using --smoke')
    parser.add_argument('--smoke', nargs='+', type=int, metavar='ID',
                        help='check a restricted set of physical setting IDs')
    parser.add_argument('--check-mat', action='store_true',
                        help='verify all designs using the optional angular-*.mat exchange')
    parser.add_argument('--compare', type=Path, help='previous full gallery folder')
    parser.add_argument('--exact', action='store_true', help='require identical tables and SVGs')
    args = parser.parse_args()
    if not args.smoke and args.output is None:
        parser.error('full rebuild needs --output')
    if args.smoke and args.compare:
        parser.error('a restricted candidate set is not comparable to the full study')
    if args.exact and not args.compare:
        parser.error('--exact needs --compare')
    if (args.primary is None) != (args.extended is None):
        parser.error('provide matching --primary and --extended directories')
    if args.primary and not args.source:
        parser.error('provide the matching --source for custom input banks')
    info = build(args.primary or BASE, args.extended or POLISH, args.source or [ROOT/'results'],
                 args.output, args.smoke, args.check_mat, args.compare)
    print(json.dumps({k:v for k, v in info.items() if k != 'input_hashes'},
                     indent=2, allow_nan=False))
    if args.exact:
        need(not info['comparison']['byte_differences'], 'reference files differ')


if __name__ == '__main__':
    main()
