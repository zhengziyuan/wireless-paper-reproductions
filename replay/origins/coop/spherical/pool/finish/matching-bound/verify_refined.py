"""Verify the common sign experiment and both stronger upper relaxations."""
from pathlib import Path
import argparse
import csv
import io
import json
import math
import numpy as np
from mr_models import ALPHA, FAST, HERE, Setting, source, require
from cell_prices import matrix, costs, CELLS, CAP
from sign_search import fixed
from refine import labels
from verify_bound import GainBox, price, cover, check_table, encode


def packets(path):
    data = {}
    for file in sorted(path.glob('proof-*.json')):
        for r in json.loads(file.read_bytes()):
            require(r['id'] not in data, 'duplicate refinement')
            data[r['id']] = r
    return data


def cells(regions):
    # Disjoint cell interiors. Two adjacent price boxes include their shared
    # endpoint, so count the elementary intervals, not the boundary values.
    require(0 < len(regions) <= CAP and all(len(r) == 18 for r in regions), 'region size')
    require(all(type(x) is int for r in regions for x in r[:12]), 'integer index')
    v = np.array([r[:12] for r in regions]).reshape(-1, 6, 2)
    lo, hi = v[:, :, 0], v[:, :, 1]
    require(lo.min() >= 0 and hi.max() <= CELLS and np.all(hi > lo), 'cell boundaries')
    volume = sum(math.prod(map(int, row)) for row in hi-lo)
    require(volume == CELLS**6, 'reciprocal cell volume')
    clash = np.minimum(hi[:, None], hi[None]) > np.maximum(lo[:, None], lo[None])
    require(np.count_nonzero(clash.all(axis=2)) == len(v), 'cell interiors overlap')


def inspect_prices(state, packet, tests=False):
    if 'extra' in packet:
        proof = packet['extra']
        box = GainBox(state)
        cover(proof['leaves'], 32, limit=1024)
        high = max(price(box, t) for t in proof['leaves'])
        count = len(proof['leaves'])
    elif 'cell' in packet:
        proof = packet['cell']
        regions = proof['price_regions']
        cells(regions)
        if tests:
            for fake in (regions[1:], regions+regions[:1]):
                try:
                    cells(fake)
                except ValueError:
                    continue
                raise RuntimeError('broken partition accepted')
        W = matrix(state)
        high = 0.
        for row in regions:
            lam = np.array(row[12:])
            require(lam.min() > 0. and abs(lam.sum()-1.) <= 1.e-9, 'positive simplex')
            for k in range(6):
                s = slice(row[2*k], row[2*k+1]+1)
                den = lam[k]*W[k][k][s]
                for i in range(6):
                    if i != k:
                        v = slice(row[2*i], row[2*i+1]+1)
                        den += lam[i]*np.min(W[k][i][s, v], axis=1)
                require(den.min() > 0., 'positive regional prices')
                high = max(high, lam[k]/den.min())
        count = len(regions)
        check_fold(state, W, np.exp(1j*np.array(packet['search']['angles'])))
        check_fold(state, W, np.ones((6, state.ch.m), complex))
        check_fold(state, W, np.exp(.17j*np.arange(6*state.ch.m).reshape(6, -1)**2))
    else:
        return None, 0
    require(high <= proof['upper'] and math.isclose(high*1.00000002, proof['upper'],
            rel_tol=2.e-9), 'regional bound')
    return proof['upper'], count

def check_fold(state, W, z):
    ch = state.ch
    s = ch.moments(z)
    mr = s.mr(True)
    q = mr.power[0]
    exact = (mr.intf[0].T+mr.leak[0, :, None]*s.offset/ch.cfg.limit)/(q[:, None]*q[None, :])
    weights = []
    for k, term in enumerate(state.terms):
        y, _ = costs(state, term)
        t = 1./q[k]
        j = int(np.searchsorted(y, t))
        require(1 <= j <= CELLS, 'reciprocal moment range')
        w = np.zeros_like(y)
        w[j] = (t-y[j-1])/(y[j]-y[j-1])
        w[j-1] = 1.-w[j]
        weights.append(w)
    for k in range(6):
        for i in range(6):
            bound = weights[k]@W[k][i]
            if i != k:
                bound = bound@weights[i]
            require(bound <= exact[k, i]*(1.+1.e-8)+1.e-11, 'folded user price')


def aligned(ch, angles, p):
    state = ch.moments(np.exp(1j*angles))
    mr = state.mr(True)
    s, den, sat, gt = mr.metrics(ALPHA*p)
    ratio = s/den
    require(p.min() >= 0. and ratio.min() > 0. and
            max(sat) < ch.cfg.power and gt < ch.cfg.limit, 'backed-off controls')
    return dict(value=float(min(ratio)), total=float(np.log2(1.+ratio).sum()),
                sat=float(ch.cfg.power-max(sat)), gt=float(ch.cfg.limit-gt))


def third(ch, angles, p):
    # Compare the direct/reflected cross term, leakage per watt and spill
    # from stream 3 into the other five receivers before and after the search.
    state = ch.moments(np.exp(1j*angles))
    mr = state.mr(True)
    k = 2
    axis = ch.d[0, k]
    via = state.path[0, k]
    x = 2.*np.vdot(axis, via).real
    q = mr.power[0, k]
    volume = p[0, k]*ALPHA*q
    others = np.arange(6) != k
    sent = (mr.intf[0, others, k]/state.offset[others]).sum()/q
    return dict(cross=float(x), q=float(q), watts=float(volume), gt_per_W=float(mr.leak[0, k]/q),
                other_per_W=float(sent), other_total=float(sent*volume))


def summary(tag, state, item, prior, matched, report):
    ch = state.ch
    r = item['search']
    a, p = np.array(r['angles']), np.array(r['powers'])
    active = aligned(ch, a, p)
    old = aligned(ch, np.array(prior['angles']), np.array(prior['coeff']))
    paired = aligned(ch, np.array(matched['angles']), np.array(matched['coeff']))
    require(abs(r['lower']-active['value']) < 1.e-9 and
            abs(float(report['lower'])-old['value']) < 1.e-9, 'physical replay')
    v, g, power, rho, fixed_upper = fixed(ch, a)
    require(abs(v-r['nominal']) < 1.e-8 and
            abs(fixed_upper-r['fixed_upper']) <= 5.e-8, 'final power step')
    require(len(r['starts']) == 3 and r['code'] in [x['code'] for x in r['starts']],
            'budget records')
    alt, count = inspect_prices(state, item, tests=tag == 'S011')
    u = float(report['upper'])
    retained = max(paired['value'], active['value'])
    low, high = max(old['value'], retained), min(u, u if alt is None else alt)
    require(low <= high, 'new physical value exceeds upper')
    statuses = [x['status'] for x in r['starts']]
    gain = 100.*(active['value']/old['value']-1.)
    result = dict(case=tag, original=old['value'], matched=paired['value'], signed=active['value'],
                  matched_best=retained, change_pct=gain, matched_change_pct=100.*(active['value']/paired['value']-1.),
                  matched_rate=paired['total'],
                  original_rate=old['total'], signed_rate=active['total'], watts=active['sat'],
                  gt=active['gt'], code=r['code'], gradient=r['gradient'],
                  derivative_error=r['derivative'], changed_set=int(r['switched']),
                  refinements=3, calls=68+sum(x['calls'] for x in r['starts']),
                  cap_stops=statuses.count(1), other_stops=sum(x not in (0, 1) for x in statuses),
                  original_upper=u, other_upper=alt if alt is not None else '',
                  regions=count, lower=low, upper=high, gap_pct=100.*(high/low-1.))
    diag = None
    if ch.j == 1:
        old_a = np.array(prior['angles'])
        start = third(ch, old_a, np.array(prior['coeff']))
        stop = third(ch, a, p)
        trial = old_a.copy()
        trial[2] = a[2]
        _, _, tx, _, _ = fixed(ch, trial)
        replaced = aligned(ch, trial, tx)
        diag = dict(case=tag, original=old['value'], third_only=replaced['value'],
                    signed=active['value'])
        for field in start:
            diag['old_'+field] = start[field]
            diag['new_'+field] = stop[field]
    return result, diag

def build(records, ids, baseline=HERE):
    cfg, states, _ = source()
    matched = {}
    folder = HERE.parent.parent/'matched'
    for p in sorted(folder.glob('family-*.json')):
        for row in json.loads(p.read_bytes())['points']:
            if row['method'] == FAST:
                require(row['case'] not in matched, 'repeated candidate family')
                matched[row['case']] = row['endpoint']
    for row in json.loads((folder/'finish/updates.json').read_bytes())['updates']:
        if row['method'] == FAST:
            matched[row['case']] = row['endpoint']
    require(set(matched) == set(labels()), '60/84 role coverage')
    with (baseline/'bounds.csv').open(newline='', encoding='utf8') as f:
        previous = {r['case']: r for r in csv.DictReader(f) if r['method'] == FAST}
    updates, third_rows = [], []
    for tag in ids:
        state = Setting(cfg[tag], FAST)
        result, data = summary(tag, state, records[tag], states[tag]['methods'][FAST], matched[tag], previous[tag])
        updates.append(result)
        if data is not None:
            third_rows.append(data)
    lookup = {row['case']: row for row in updates}
    pairs = []
    with (baseline/'architectures.csv').open(newline='', encoding='utf8') as f:
        for r in csv.DictReader(f):
            if r['multi'] not in lookup or r['single'] not in lookup:
                continue
            a, b = lookup[r['multi']], lookup[r['single']]
            low, high = a['lower']/b['upper'], a['upper']/b['lower']
            first = 'first' if low > 1. else 'second' if high < 1. else 'open'
            require(first == r['separation'] and low >= float(r['ratio_low'])-1.e-8 and
                    high <= float(r['ratio_high'])+1.e-8, 'consistent nested comparison')
            row = {k: r[k] for k in ('multi', 'single', 'leo_dB', 'limit', 'latitude', 'rows')}
            row.update(original_nominal=float(r['nominal_ratio']),
                       original_reserved=a['original']/b['original'],
                       matched_reserved=a['matched']/b['matched'],
                       single_only=a['matched']/b['matched_best'], signs_only=a['signed']/b['signed'],
                       matched_augmented=a['matched_best']/b['matched_best'],
                       nominal_ratio=a['lower']/b['lower'], ratio_low=low,
                       ratio_high=high, separation=first)
            pairs.append(row)
    return {'signs.csv': updates, 'third.csv': third_rows, 'refined.csv': pairs}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--records', type=Path, default=HERE/'refinements')
    p.add_argument('--baseline', type=Path, default=HERE, help='first-pass table directory')
    p.add_argument('--only', nargs='+', help='selected case labels')
    p.add_argument('--all', action='store_true')
    p.add_argument('--out', type=Path, help='new table directory with --all')
    a = p.parse_args()
    require(not a.out or a.all, '--out requires --all')
    require(not a.only or not a.all, 'choose --only or --all')
    ids = labels() if a.all else (a.only or ['M045', 'M046', 'M056', 'S007', 'S011', 'S088', 'S092'])
    records = packets(a.records)
    require(len(ids) == len(set(ids)) and set(ids) <= records.keys(), 'missing or repeated case')
    tables = build(records, ids, a.baseline)
    if a.all:
        require([len(q) for q in tables.values()] == [120, 96, 96], 'table sizes')
        if a.out:
            a.out.mkdir(parents=True, exist_ok=False)
        for name, rows in tables.items():
            if a.out:
                with (a.out/name).open('x', encoding='utf8', newline='') as f:
                    f.write(encode(rows))
            else:
                check_table(rows, HERE/name)
    else:
        for r in tables['signs.csv']:
            print(r['case'], format(r['lower'], '.9g'), format(r['upper'], '.9g'))
    print('verified', len(ids), 'signed searches and', len(tables['refined.csv']), 'pairs')


if __name__ == '__main__':
    main()
