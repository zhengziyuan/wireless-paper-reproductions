"""Read small publication rows without loading solver archives."""
from collections import Counter
import csv
import math
from beams import HERE, read, require, schedule, GATE

FIELDS = ['start', 'binary_snr', 'final_projected', 'all_stops', 'cap_exits', 'failure_exits']
STAGES = ['mu_count', 'max_projected', 'min_rowmean', 'max_rowmean', 'rowmean_passes']
REASON = ['final_reason']


def checked_rows(path, suffix):
    with path.open(encoding='ascii', newline='') as f:
        r = csv.reader(f)
        names = FIELDS + suffix
        require(next(r) == names, 'column order')
        for row in r:
            require(len(row) == len(names), 'size')
            z = {k: v if k == 'final_reason' else float(v) if k in
                 ('binary_snr', 'final_projected', 'max_projected', 'min_rowmean', 'max_rowmean')
                 else int(v) for k, v in zip(names, row)}
            yield z


def check_rows(rows, expected, suffix):
    outcomes, stages, printed, reasons = Counter(), 0, 0, Counter()
    best = None
    for i, z in enumerate(rows, 1):
        require(z['start'] == i, 'start order')
        for k in FIELDS[1:] + ([] if suffix != STAGES else STAGES):
            require(z[k] >= 0 and math.isfinite(z[k]), 'domain')
        require(z['all_stops'] in (0, 1), 'stop flag')
        if z['all_stops']:
            require(z['final_projected'] <= GATE and not z['cap_exits'] and not z['failure_exits'], 'early miss')
        if suffix == STAGES:
            h = len(schedule(i))
            require(z['all_stops'] == 1 and z['mu_count'] == h, 'mu budget')
            require(z['final_projected'] <= z['max_projected'] <= GATE, 'projected')
            require(z['min_rowmean'] <= z['max_rowmean'] and z['rowmean_passes'] <= h, 'range')
            require((z['rowmean_passes'] == 0) == (z['min_rowmean'] > GATE), 'min criterion')
            require((z['rowmean_passes'] == h) == (z['max_rowmean'] <= GATE), 'max criterion')
            stages += h
            printed += z['rowmean_passes']
        if suffix == REASON:
            reasons[z['final_reason']] += 1
        outcomes['starts'] += 1
        outcomes['passed'] += z['all_stops']
        outcomes['inner_caps'] += z['cap_exits']
        outcomes['inner_failures'] += z['failure_exits']
        outcomes['final_pass_earlier_miss'] += int(z['final_projected'] <= GATE and not z['all_stops'])
        if best is None or z['binary_snr'] > best['binary_snr']:
            best = z
    require(outcomes['starts'] == expected, 'complete index range')
    out = dict(outcomes, highest_index=best['start'], maximum=best['binary_snr'])
    if suffix == STAGES:
        out.update(stages=stages, projected_passes=stages, rowmean_passes=printed)
    if suffix == REASON:
        out['reasons'] = dict(reasons)
    return out

# Separate the failed default-cap bank and the partial Fig. 11 point.
def specifications():
    for group in ('7py', '7mat', '8legacy', '8py', '8mat'):
        for s in ('MIS', 'SMS'):
            yield group, s, 6000, STAGES if group.endswith('mat') else []
    for code, size in [('0MIS', 6000), ('0SMS', 6000), ('1MIS', 1726), ('1SMS', 1726)]:
        yield '11-index', code, size, REASON


def name(group, scheme, i):
    return 'part-' + group + '-' + scheme + '-' + str(i).zfill(2) + '.csv'


def verify_all(base, selected):
    computed = {}
    for group, s, expected, suffix in specifications():
        rows = []
        for i in range(math.ceil(expected / 1500)):
            part = list(checked_rows(base / name(group, s, i), suffix))
            require(len(part) == min(1500, expected - 1500*i), 'part length')
            rows.extend(part)
        v = check_rows(rows, expected, suffix)
        computed[group + '-' + s] = v
        if group == '8legacy' or s in ('1MIS', '1SMS'):
            continue
        f = '11' if group == '11-index' else group[0]
        lang = 'matlab' if group.endswith('mat') else 'python'
        t = selected[f][lang][s[-3:]]
        row = rows[t['start']-1]
        require(row['binary_snr'] == t['saved_binary'] and row['final_projected'] == t['saved_kkt']
                and bool(row['all_stops']) == t['recorded_stops_pass'], 'same saved state')
        require(0 <= v['maximum'] - row['binary_snr'] < 1e-13, 'selection')
    return computed

