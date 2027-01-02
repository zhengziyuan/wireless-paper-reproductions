"""Check all node prices, integer coverage and physical witnesses, without an LP."""
from pathlib import Path
import argparse
import csv
import io
import json
import math
import numpy as np
from gain_box import GainBox, reciprocal
from mr_models import source, Setting, HERE, FAST, STAT
from quadratic import require, audit, apply

SHORT = (90, 91, 120, 240, 328)


def read(path):
    records = {}
    for f in sorted(path.glob('price-*.json')):
        for r in json.loads(f.read_bytes()):
            i = r['id']
            require(i not in records and 0 <= i < 336, 'invalid witness index')
            records[i] = r
    require(records, 'no witness files')
    return records


def cover(rows, n, limit=256):
    """A disjoint union of products with exact integer volume n**6."""
    masks = [row[:6] for row in rows]
    require(1 <= len(rows) <= limit and all(type(x) is int and 0 < x < 2**n
            for row in masks for x in row), 'mask domain')
    volume = sum(math.prod(v.bit_count() for v in row) for row in masks)
    require(volume == n**6, 'volume of cover')
    v = np.array(masks, dtype=np.uint64)
    overlap = np.all((v[:, None, :] & v[None, :, :]) > 0, axis=-1)
    require(np.count_nonzero(overlap) == len(rows), 'overlapping leaves')


def price(box, row):
    """Re-evaluate every column directly, independent of the LP assembly."""
    require(len(row) == 13+box.j, 'price dimension')
    lam = np.array(row[6:12], dtype=float)
    rho = np.array(row[12:], dtype=float)
    require(min(lam) >= 0. and min(rho) >= 0. and
            max(abs(lam.sum()-1.), abs(rho.sum()-1.)) < 2.e-10, 'simplex')
    lam /= lam.sum()
    rho /= rho.sum()
    v = box.points
    bits = np.array(row[:6])[:, None] >> np.arange(v.shape[1])
    high = np.max(np.where(bits[:, :, None] & 1, v, -np.inf), axis=1).T
    low = np.min(np.where(bits[:, :, None] & 1, v, np.inf), axis=1).T
    num = (box.coeff*high[:, :, None]+box.add)*lam[:, None]
    den = (box.R@rho).reshape(num.shape)
    den += np.einsum('jkdi,i->jkd', box.d, lam)
    den += np.einsum('jkdi,ji,i->jkd', box.c, low, lam)
    require(np.min(den) > 0. and np.isfinite(num/den).all(), 'positive column price')
    return float(np.max(num/den))


def prove(r, box):
    n = box.points.shape[1]
    require(r['modes'] == box.m and r['initial'][:6] == [2**n-1]*6, 'grid shape')
    root = price(box, r['initial'])
    require(abs(root-r['root']) <= 1.e-9*root, 'unpartitioned price')
    cover(r['leaves'], n)
    peak = max(price(box, row) for row in r['leaves'])
    require(peak <= r['upper'] and abs(peak*1.00000002-r['upper']) < 1.e-9*peak,
            'upper price')
    return peak


def negative(r, box):
    """Damaged covers and prices must fail even when the primal state is sound."""
    require(len(r['leaves']) > 1, 'test requires multiple leaves')
    invalid = [dict(r, leaves=r['leaves'][1:]),
               dict(r, leaves=r['leaves']+[r['leaves'][0]]),
               dict(r, upper=r['upper']*.9)]
    first = r['leaves'][0].copy()
    first[6] = -1.
    invalid.append(dict(r, leaves=[first]+r['leaves'][1:]))
    for fake in invalid:
        try:
            prove(fake, box)
        except ValueError:
            continue
        raise RuntimeError('invalid proof accepted')

def compare_phase(state, box, z):
    """Check the algebra against the direct channel, without optimizing angles."""
    ch = state.ch
    raw = ch.moments(z)
    mr = raw.mr(state.fast)
    u = mr.power/raw.offset
    require(np.min(u-box.points.min(axis=1).T) >= -1.e-10 and
            np.max(u-box.points.max(axis=1).T) <= 1.e-10, 'gain projection')
    for t in state.terms:
        j, k = t.j, t.k
        x = np.r_[1., z[k]/np.sqrt(ch.m)]
        q = mr.power[j, k]
        require(abs(apply(t.q, x)-q) < 1.e-10 and
                abs(apply(t.variance, x)-mr.intf[j, k, k]) < 1.e-10 and
                abs(apply(state.geo[k], x)-raw.offset[k]) < 1.e-10, 'lifted moment')
        w = np.ones(1)
        if state.fast:
            # Recompute the same one-axis support, including rounding, to
            # recover exactly the knot order used by the row generator.
            from quadratic import direction
            top = direction(t.q, state.geo[k], state.eta[k])
            y, _ = reciprocal(t, top, state.eta[k], state.geo[k])
            v = 1./q
            b = min(len(y)-1, max(1, int(np.searchsorted(y, v))))
            require(y[b-1] <= v <= y[b] and y[b] > y[b-1], 'reciprocal bracket')
            w = np.zeros(box.m)
            w[b] = (v-y[b-1])/(y[b]-y[b-1])
            w[b-1] = 1.-w[b]
        a = (box.coeff[j, k]@w)*u[j, k]+box.add[j, k]@w
        costs = (w@box.c[j, k])*u[j]+w@box.d[j, k]
        leak = w@box.R.reshape(ch.j, 6, box.m, ch.j+1)[j, k, :, 0]
        require(a >= u[j, k]-1.e-9 and
                np.max(costs-mr.intf[j, :, k]/q/raw.offset) < 1.e-9 and
                leak <= mr.leak[j, k]/q/ch.cfg.limit*(1.+1.e-8)+1.e-11, 'physical row')


def verify(r, cfgs, labels, data, tests=False):
    key, name = labels[r['id']]
    require((key, name) == (r['case'], r['method']), 'physical key')
    cfg = cfgs[key]
    rec = data[key]['methods'][name]
    audit.reset()
    state = Setting(cfg, name)
    box = GainBox(state)
    peak = prove(r, box)
    lower = state.witness(rec)
    require(peak >= lower['lower'], 'feasible lower point exceeds price')
    if tests:
        negative(r, box)
    compare_phase(state, box, np.exp(1j*np.asarray(rec['angles'])))
    compare_phase(state, box, np.ones((6, cfg.cells), complex))
    compare_phase(state, box, np.exp(1j*np.arange(6*cfg.cells).reshape(6, -1)**2*.291))
    row = dict(id=r['id'], case=key, method=name, leo_dB=cfg.leo_db, ru_dB=cfg.ground_db,
               cells=cfg.cells, limit=cfg.limit, per_LEO_W=cfg.power, latitude=cfg.single,
               rows=cfg.fields().get('antenna_rows', 6 if cfg.single else 4))
    row.update(lower)
    row.update(unbranched=r['root'], upper=r['upper'],
               gap_pct=100.*(r['upper']/lower['lower']-1.),
               leaves=len(r['leaves']), lps=r['lps'], supports=r['supports'],
               shifts=r['shifted'])
    return row

def compare(a, b):
    lo = a['lower']/b['upper']
    hi = a['upper']/b['lower']
    winner = 'first' if lo > 1. else 'second' if hi < 1. else 'open'
    return dict(nominal_ratio=a['nominal']/b['nominal'], ratio_low=lo,
                ratio_high=hi, separation=winner)


def tables(rows):
    index = {(r['case'], r['method']): r for r in rows}
    require(len(index) == 336, 'full set required to write tables')
    architecture = []
    rules = []
    for r in rows:
        if r['method'] != FAST:
            continue
        if not r['latitude']:
            rules.append(dict(case=r['case'], **compare(r, index[r['case'], STAT])))
            continue
        match = [a for a in rows if a['method'] == FAST and a['latitude'] == 0 and
                 a['per_LEO_W'] == 50. and all(a[k] == r[k] for k in
                 ('leo_dB', 'ru_dB', 'cells', 'limit'))]
        require(len(match) == 1 and r['per_LEO_W'] == 150., 'architecture budget')
        a = match[0]
        architecture.append(dict(multi=a['case'], single=r['case'], leo_dB=r['leo_dB'],
                                  limit=r['limit'], latitude=r['latitude'], rows=r['rows'],
                                  **compare(a, r)))
    require(len(rules) == 120 and len(architecture) == 96, 'pairing')
    return {'bounds.csv': rows, 'architectures.csv': architecture, 'rules.csv': rules}


def encode(rows):
    stream = io.StringIO(newline='')
    writer = csv.writer(stream, lineterminator='\n')
    writer.writerow(rows[0])
    for r in rows:
        writer.writerow([format(v, '.15g') if isinstance(v, float) else v for v in r.values()])
    return stream.getvalue()


def check_table(rows, path):
    with path.open(encoding='utf8', newline='') as f:
        parsed = list(csv.DictReader(f))
    require(len(rows) == len(parsed), 'table length')
    for expected, have in zip(rows, parsed):
        require(list(have) == list(expected), 'table columns')
        for name, x in expected.items():
            if isinstance(x, str):
                ok = have[name] == x
            else:
                ok = math.isclose(float(have[name]), x, rel_tol=1.e-8, abs_tol=1.e-12)
            require(ok, (str(path.name), name, have[name], x))


def review(records, ids):
    cfgs, data, labels = source()
    return [verify(records[i], cfgs, labels, data, tests=(i == 90)) for i in ids]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--records', type=Path, default=HERE/'certificates')
    p.add_argument('--all', action='store_true', help='all 336 cases and all three tables')
    p.add_argument('--only', nargs='+', type=int, help='selected zero-based index or indices')
    p.add_argument('--out', type=Path, help='new directory for three tables with --all')
    a = p.parse_args()
    require(not a.out or a.all, '--out requires --all')
    require(not a.only or not a.all, 'choose --only or --all')
    records = read(a.records)
    ids = range(336) if a.all else (a.only or SHORT)
    require(len(set(ids)) == len(ids) and set(ids) <= records.keys(), 'missing or repeated index')
    rows = review(records, ids)
    if a.all:
        if a.out:
            a.out.mkdir(parents=True, exist_ok=False)
        for name, content in tables(rows).items():
            if a.out:
                with (a.out/name).open('x', encoding='utf8', newline='') as f:
                    f.write(encode(content))
            else:
                check_table(content, HERE/name)
    else:
        for x in rows:
            print(x['case'], x['method'], format(x['lower'], '.8g'), format(x['upper'], '.8g'))
    print('verified', len(rows), 'settings,', sum(r['leaves'] for r in rows), 'price regions')


if __name__ == '__main__':
    main()
