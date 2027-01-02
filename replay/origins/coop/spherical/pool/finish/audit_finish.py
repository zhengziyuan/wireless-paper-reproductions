"""Replay the incremental experiment. No search or optimization is invoked."""
import argparse
from collections import Counter
import csv
from io import StringIO
import json

from close_angles import (ALLOWANCE, AP, AP_BLOCK, CLOSED, GRADIENT, HERE, PA,
                          Path, channels, check_metrics, differential_test,
                          groups, maximum, need, np, recover, selected, short,
                          contract, derivatives, quadratics,
                          tight, write)
from audit import compare


def collect(path):
    result = {}
    for p in sorted(path.glob('angles-*.json')):
        for item in json.loads(p.read_bytes()):
            index = item['index']
            need(isinstance(index, int) and index not in result, 'unique index')
            result[index] = item
    need(set(result) == set(range(73)), 'incomplete run')
    return [result[i] for i in range(73)]


def trace(row, old, new):
    path = row['path']
    peak = old['value']
    for step, h, lo, hi, g, block in path:
        need(step in ('L', 'B', 'P') and 0 <= h < 18 and lo > 0. and np.isfinite(g)
             and abs(hi-lo) <= CLOSED*max(1., hi) and lo >= peak-ALLOWANCE*max(1., peak)-1.e-13,
             'accepted-step value')
        need((block is not None) == (row['method'] == AP), 'block applicability')
        peak = max(peak, lo)
    stats = row['counts']
    need(stats['calls'] == len(path) + stats.get('reject', 0) + stats.get('no_interval', 0),
         'trial accounting')
    need(path and path[-1][2:4] == [new['value'], new['upper']]
         and path[-1][4:] == [new['control']['gradient'], new['control']['block']],
         'trace endpoint')


def rate(record):
    return float(np.log2(1.+np.asarray(record['sinr'])).sum())


def paired(index, key, name, old, new):
    x, y = old['value'], new['value']
    return dict(index=index, case=key, method=name, before=x, after=y, change=y-x,
                fraction=(y-x)/x, upper0=old['upper'], upper1=new['upper'],
                beyond=y-old['upper'], gap=new['gap'], peak_w=max(new['power']), gt=new['gt'],
                sum0=rate(old), sum1=rate(new))


def overlay(cfgs, base, rows, work):
    """Associate every revised multi-AP control with both of its repriced PAs."""
    merged = {k: dict(v, methods=dict(v['methods'])) for k, v in base.items()}
    commands, pa = [], []
    for i, (key, name) in enumerate(work):
        row = rows[i]
        incoming = row['methods']
        expected = {name}
        if name == AP and not cfgs[key].single:
            expected.update(PA.values())
        need((i, key, name) == (row['index'], row['case'], row['method'])
             and set(incoming) == expected and row['closed'], 'identity or missing PA')
        for method, out in incoming.items():
            old = base[key]['methods'][method]
            merged[key]['methods'][method] = out
            item = paired(i, key, method, old, out)
            need(out['certified'] and abs(out['gap']) <= CLOSED, 'tight interval')
            if name == method:
                trace(row, old, out)
                src, dst = old['control'], out['control']
                need(not src['balanced'] and dst['balanced'] and
                     item['change'] >= -ALLOWANCE*max(1., item['before'])-1.e-13,
                     'eligible improvement')
                commands.append(dict(item, grad0=src['gradient'], grad1=dst['gradient'],
                                     block0=src['block'], block1=dst['block'],
                                     accepted=len(row['path']), trials=row['counts']['calls'],
                                     mask_changes=row['changed']))
            else:
                need('angles' not in out and 'control' not in out, 'PA commanded by AP')
                pa.append(item)
    need(len(commands) == 73 and len(pa) == 76, 'updated endpoints')
    return merged, commands, pa


def compare_budgets(cfgs, base, merged):
    """All ordered pairs under the partial order used in the pooled test."""
    changes = []
    tests = 0
    edges = 0
    for a, b in zip(compare(base, cfgs), compare(merged, cfgs), strict=True):
        tests += 1
        edges += b['cover']
        need(all(a[k] == b[k] for k in ('low', 'high', 'method', 'cover')),
             'same-channel pair')
        if a['drop'] or b['drop']:
            changes.append(dict(low=b['low'], high=b['high'], method=b['method'],
                                cover=b['cover'], before_low=a['earlier'],
                                before_high=a['later'], before_drop=a['drop'],
                                after_low=b['earlier'], after_high=b['later'],
                                after_drop=b['drop']))
    need(tests == 4592 and edges == 624, 'same-channel budget comparisons')
    return changes


def csv_text(rows):
    buf = StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(v, '.14g') if isinstance(v, float) else v
                         for k, v in row.items()})
    return buf.getvalue()


def compare_table(file, text):
    """Allow last-bit variation in the sum of six base-two logarithms."""
    header = list(csv.reader(text.splitlines()))
    copy = list(csv.reader(file.read_text(encoding='utf8').splitlines()))
    need(header[0] == copy[0], 'published columns')
    for x, y in zip(header[1:], copy[1:], strict=True):
        for title, a, b in zip(header[0], x, y, strict=True):
            derived = title in ('sum0', 'sum1') or (file.name == 'phase_bounds.csv' and title != 'case')
            need(a == b or (derived and abs(float(a)-float(b)) < 2.e-9*max(1., abs(float(a)))),
                 ('published value', file.name, title, a, b))


def export(merged, directory):
    """Temporary files for ../../check_exact.m, written only by explicit request."""
    dest = directory/'states'
    directory.mkdir(parents=True, exist_ok=False)
    dest.mkdir()
    for prefix, label in [('M', 'multi'), ('S', 'single')]:
        records = [dict(key=k, id=r['id'], settings=r['settings'], profile='exact',
                        methods={name: short(q) for name, q in r['methods'].items()})
                   for k, r in merged.items() if k.startswith(prefix)]
        for begin in range(0, len(records), 12):
            write(dest/f'{label}-{begin:03d}.json', records[begin:begin+12])


def fixed_beam_bounds(p):
    """A dual upper bound over all unit phases, *with these AP beams fixed*.

    For Q = A - f B and y = Re(conj(x)*(Qx)), cI+diag(y)-Q >= 0 implies
    z^H Q z <= sum(y) + len(y)*c for any vector of unit phases z.  All
    user blocks are disjoint.  Testing this sufficient condition is cheap.
    Floating point check with explicit slack, no interval arithmetic.
    """
    ch, v = p.x.ch, p.sol['v']
    least = []
    deviations = []
    curvature = []
    for i, phase in enumerate(p.x.phase):
        a, b = quadratics(ch, v, i)
        f, _, h = derivatives(a, b, phase)
        x = np.r_[1., phase]
        q = a-f*b
        q = .5*(q+q.conj().T)
        y = (x.conj()*(q@x)).real
        excess = q-np.diag(y)
        scale = max(1., np.linalg.norm(a, np.inf), f*np.linalg.norm(b, np.inf))
        pad = 16.*len(x)*np.finfo(float).eps*scale
        c = max(0., np.linalg.eigvalsh(excess)[-1])+pad
        np.linalg.cholesky(c*np.eye(len(x))-excess)
        floor = 1.+ch.gv[i]+contract(ch.cov[:, i:i+1], v).sum()
        err = (y.sum()+len(x)*c)/floor
        need(err >= 0. and np.isfinite(err) and floor >= 1., 'AP phase-only bound')
        deviations.append(float(err))
        least.append(f+err)
        curvature.append(float(np.linalg.eigvalsh(h)[-1]))
    joint = float(min(least)-p.g)
    need(joint >= -1.e-10, 'fixed-beam joint bound')
    return max(0., joint), max(deviations), max(curvature)


def verify(path, full=False, archived=True):
    cfgs, base, work = selected()
    rows = collect(path)
    merged, results, pa = overlay(cfgs, base, rows, work)
    changes = compare_budgets(cfgs, base, merged)
    count = Counter()
    ap_bounds = []
    maxima = Counter()
    pending = {pair: i for i, pair in enumerate(work)}
    for key, cfg in cfgs.items():
        revised = merged[key]['methods']
        affected = [name for name in groups(cfg) if (key, name) in pending]
        if not full and not affected:
            continue
        ch = channels(cfg)[0]
        # Recheck coefficients outside the optimization implementation.
        if full:
            subset = revised
        else:
            subset = {name: revised[name] for name in affected}
            if AP in affected and not cfg.single:
                subset.update({name: revised[name] for name in PA.values()})
        maxima['metric_error'] = max(maxima['metric_error'], check_metrics(cfg, subset))
        count['endpoints'] += len(subset)
        for name in groups(cfg):
            index = pending.get((key, name))
            if index is None and not full:
                continue
            rec = revised[name]
            p = recover(ch, name, rec)
            evidence = differential_test(p)
            b = p.block_norm() or 0.
            g = maximum(p.grad)
            need(g <= GRADIENT and b <= AP_BLOCK and p.balanced()
                 and evidence['maximum'] <= GRADIENT, 'angle tests')
            count['stationary_tests'] += 1
            count['coordinate_shifts'] += p.grad.size
            count['hessian_probes'] += 6*int(p.ap)
            for measure, value in [('gradient', g), ('ap_block', b), ('gap', abs(p.sol['gap'])),
                                   ('shift_error', evidence['shift']),
                                   ('hessian_error', evidence.get('curvature', 0.))]:
                maxima[measure] = max(maxima[measure], value)
            if p.ap:
                joint, individual, curvature = fixed_beam_bounds(p)
                maxima['all_fixed_beam_improvement_bound'] = max(
                    maxima['all_fixed_beam_improvement_bound'], joint)
                maxima['all_block_improvement_bound'] = max(
                    maxima['all_block_improvement_bound'], individual)
                count['positive_hessian_above_1e-8'] += int(curvature > 1.e-8)
                count['fixed_beams'] += 1
            if index is None:
                continue
            row = rows[index]
            start = recover(ch, name, base[key]['methods'][name])
            need(not start.balanced() and tight(p), 'before/after classification')
            for point, key2, tests in ((start, 'before', differential_test(start)),
                                       (p, 'after', evidence)):
                need(max(abs(value-row[key2][k]) for k, value in tests.items()) < 2.e-8
                     and all(np.isfinite(value) for value in tests.values()),
                     'recorded derivative test')
                maxima['pair_shift_error'] = max(maxima['pair_shift_error'], tests['shift'])
                maxima['pair_hessian_error'] = max(maxima['pair_hessian_error'],
                                                    tests.get('curvature', 0.))
            if p.ap:
                lo, up, eig = fixed_beam_bounds(start)
                ap_bounds.append(dict(case=key, joint0=lo, joint1=joint, individual0=up,
                                      individual1=individual, eig0=eig, eig1=curvature))
            snap = start.snapshot()
            need(row['initial'].keys() == snap.keys() and
                 all(row['initial'][k] is None if v is None
                     else abs(v-row['initial'][k]) < 2.e-8 for k, v in snap.items()),
                 'source identity')
            need(row['replay'] < 1.e-8, 'recorded replay error')
            count['before'] += 1
    need(count['before'] == 73 and count['stationary_tests'] == (552 if full else 73)
         and count['endpoints'] == (1152 if full else 149), 'coverage')
    need(len(ap_bounds) == 43, 'all AP pre/post bounds')
    tables = {'phase_bounds.csv': csv_text(ap_bounds), 'finish.csv': csv_text(results), 'pa.csv': csv_text(pa),
              'comparisons.csv': csv_text(changes)}
    if archived:
        for name, text in tables.items():
            compare_table(HERE/name, text)
    stats = dict(count=dict(count), maxima=dict(maxima),
                 trials=sum(q['trials'] for q in results),
                 accepted=sum(q['accepted'] for q in results),
                 drops=sum(q['after_drop'] for q in changes),
                 affected_gap=max(abs(q['gap']) for q in results+pa))
    return stats, tables, merged


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--archive', type=Path, help='Use a fresh run instead of comparing published tables')
    ap.add_argument('--full', action='store_true', help='Replay all 1152 endpoints and 552 phase tests')
    ap.add_argument('--tables', type=Path, help='New directory for recomputed tables')
    ap.add_argument('--export', type=Path, help='New MATLAB input directory with all merged states')
    args = ap.parse_args()
    stats, tables, merged = verify(args.archive or HERE/'states', args.full or bool(args.export),
                                   args.archive is None)
    if args.tables:
        args.tables.mkdir(parents=True, exist_ok=False)
        for name, text in tables.items():
            with (args.tables/name).open('xb') as f:
                f.write(text.encode())
    if args.export:
        export(merged, args.export)
    print(json.dumps(stats, allow_nan=False, sort_keys=True))


if __name__ == '__main__':
    main()
