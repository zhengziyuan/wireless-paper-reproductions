"""Separate the cost of keeping old commands from that of keeping old transmit policies."""
import argparse
import csv
from html import escape
import io
from pathlib import Path
from statistics import median

import numpy as np

from propagate import COOP, HERE, channels, need
from wave_compare import previous
from wave_report import case, emit
from wave_prices import certify
from clean_table import table
from moments import norm2
from panels import BLUE, GRID, INK, ORANGE, SEA, SOFT, Sheet
from power import Problem, solve
from replay import independent

PAIRS = {'AP-AO': 'AP-NoRIS', 'MR-S-TS': 'MR-S-NoRIS', 'MR-TTS-TS': 'MR-TTS-NoRIS'}
KEYS = ('held', 'active_update', 'fresh')
LABELS = ('Old RIS and held policy', 'Old RIS with active update', 'New phases and beams')
COLORS = (ORANGE, BLUE, SEA)


def source(text):
    rows = list(csv.DictReader(io.StringIO(text)))
    out = {(r['case'], r['method']): r for r in rows}
    need(len(out) == len(rows), 'unique case and method')
    return out


def reallocate(state, method):
    prob = Problem(state, None if method.startswith('AP') else state.mr('TTS' in method))
    sol = certify(prob, solve(prob))
    weights = norm2(sol['v']) if method.startswith('AP') else sol['v']
    report = dict(active_update=sol['value'], upper=sol['upper'], relative_gap=sol['gap'],
                  certified=int(sol['certified']), max_power=float(max(sol['power'])), gt=sol['gt'],
                  initial_gap=sol.get('price_correction', {}).get('initial_gap', ''))
    for name, values in (('sinr', sol['sinr']), ('coeff', weights.flat), ('t', sol['t']), ('rho', sol['rho'])):
        report.update({f'{name}_{i+1}': float(x) for i, x in enumerate(values)})
    return report


def audit(state, method, row):
    cfg = state.ch.cfg
    def vector(name, n):
        return np.array([float(row[f'{name}_{i+1}']) for i in range(n)])
    t, rho, w = vector('t', 6), vector('rho', 4), vector('coeff', 18).reshape(3, 6)
    need(abs(t.sum()-1.) < 1.e-9 and abs(rho.sum()-1.) < 1.e-9
         and min(t) >= 0. and min(rho) >= 0. and w.min() >= 0., 'allocation and dual prices')
    y, upper, power, leak, _ = independent(state, t/state.offset, rho, w, method)
    error = max(max(abs(y-vector('sinr', 6))), abs(min(y)-float(row['active_update'])),
                abs(upper-float(row['upper'])), abs(max(power)-float(row['max_power'])),
                abs(leak-float(row['gt'])))
    need(error < 1.e-6 and max(power) <= cfg.power+1.e-7 and leak <= cfg.limit+1.e-8, 'fixed RIS replay')
    need(int(row['certified']) == int(-1.e-9 <= float(row['relative_gap']) <= 2.e-7), 'power gap')
    return float(error)


def study(root=HERE, historical=COOP/'updated', verify=False):
    bank = previous(historical)
    controls = source((root/'held.csv').read_text('utf8'))
    refits = source((root/'refits.csv').read_text('utf8'))
    saved = source((root/'transfer.csv').read_text('utf8')) if verify else {}
    outputs, errors = [], []
    for cfg, signed in bank.items():
        if cfg.single:
            continue
        code = case(cfg, signed)
        ch = channels(cfg, 'sphere')[0][0]
        for method, direct in PAIRS.items():
            state = ch.moments(np.exp(1j*np.array(signed['methods'][method]['angles'])))
            base = float(refits[code, direct]['sphere'])
            hold = float(controls[code, method]['sphere'])
            fresh = float(refits[code, method]['sphere'])
            if verify:
                row = saved[code, method]
                for key, value in (('direct', base), ('fresh', fresh), ('held', hold)):
                    need(float(row[key]) == value, 'paired endpoint')
            else:
                row = dict(case=code, method=method, direct=base, held=hold, fresh=fresh,
                           **reallocate(state, method))
            errors.append(audit(state, method, row))
            outputs.append(row)
    need(len(outputs) == 360, 'three families times 120 settings')
    if verify:
        need(len(saved) == 360, 'saved endpoints')
        return max(errors)
    text = table(outputs)
    return dict(curves=text, maximum_error=max(errors))


def summarize(text):
    points = source(text)
    matrix, info = {}, {}
    for m in PAIRS:
        rows = []
        for i in range(120):
            code = f'M{i:03d}'
            row = points[code, m]
            baseline = float(row['direct'])
            z = {k: float(row[k])/baseline for k in KEYS}
            rows.append(dict(case=code, **z))
        matrix[m] = rows
        info[m] = {}
        for k in KEYS:
            ratios = [a[k] for a in rows]
            info[m][k] = dict(above=sum(v > 1.+1.e-7 for v in ratios),
                              below=sum(v < 1.-1.e-7 for v in ratios),
                              low=min(ratios), median=median(ratios), high=max(ratios))
        info[m]['active_above_fresh'] = sum(a['active_update'] > a['fresh']+1.e-7 for a in rows)
    totals = {k: sum(v[k]['above'] for v in info.values()) for k in KEYS}
    return matrix, dict(by_method=info, wins=totals, rows=len(points),
                        uncertified=sum(not int(r['certified']) for r in points.values()),
                        corrections=sum(bool(r['initial_gap']) for r in points.values()))


class TransferSheet(Sheet):
    def __init__(self):
        self.items = [
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 880" width="1440" height="880" '
            'role="img" aria-labelledby="heading information" font-family="Arial, Liberation Sans, sans-serif">',
            '<title id="heading">Reusing a phase command versus redesigning for the new geometry</title>',
            '<desc id="information">For each beam family compare the held policy, an active update '
            'at the old RIS phases and a full redesign against the corresponding direct link.</desc>']
        self.rect(0, 0, 1440, 880, '#f4f7f7')
        self.rect(0, 0, 1440, 7, SEA)
        self.text(42, 45, 'PROPAGATION CHECK     /     THREE-SATELLITE DOWNLINK', 15, SEA, 700)
        self.text(1398, 45, 'ONE SPHERICAL TERMINAL LINK PER USER', 15, SOFT, 700, 'end')
        self.text(42, 91, 'Can the same RIS commands be reused?', 36, INK, 700)
        self.text(42, 129, 'All three tests use the new geometry. Each point is the minimum SINR divided by the direct result for the same setting.', 19, SOFT)

    def dot(self, x, y, i, size=2.75):
        color = COLORS[i]
        if i == 1:
            self.rect(x-size, y-size, 2*size, 2*size, color)
        elif i == 2:
            self.items.append(f'<polygon points="{x:.3f},{y-size*1.25:.3f} {x-size*1.15:.3f},{y+size:.3f} '
                              f'{x+size*1.15:.3f},{y+size:.3f}" fill="{color}"/>')
        else:
            self.items.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{size}" fill="{color}"/>')


def draw(text):
    matrix, info = summarize(text)
    page = TransferSheet()
    for i, label in enumerate(LABELS):
        x = 54+462*i
        page.dot(x, 174, i, 5.5)
        page.text(x+17, 180, label, 18, COLORS[i], 700)
    for j, (m, rows) in enumerate(matrix.items()):
        left = 36+j*464
        page.rect(left, 204, 440, 545, '#ffffff', 12)
        page.text(left+22, 245, m, 22, INK, 700)
        page.text(left+418, 244, '120 settings', 16, SOFT, anchor='end')
        X = lambda n: left+54+358*n/119
        Y = lambda a: 515-57*a
        for tick in range(5):
            page.line(X(0), Y(tick), X(119), Y(tick), SOFT if tick == 1 else GRID,
                      1.6 if tick == 1 else 1., '5 3' if tick == 1 else '')
            page.text(left+39, Y(tick)+5, tick, 15, SOFT, anchor='end')
        for n in (0, 40, 80, 119):
            page.text(X(n), 543, f'M{n:03d}', 14, SOFT, anchor='middle')
        for n, row in enumerate(rows):
            for i, k in enumerate(KEYS):
                v = row[k]
                need(0. < v < 4., 'visible ratio')
                title = f"{m} · {row['case']} · {LABELS[i]} · {v:.6g} × direct"
                page.items.append('<g><title>'+escape(title)+'</title>')
                page.dot(X(n), Y(v), i)
                page.items.append('</g>')
        page.line(left+22, 566, left+418, 566, GRID)
        page.text(left+24, 597, 'Policy', 15, SOFT, 700)
        page.text(left+304, 597, 'Median ratio', 15, SOFT, 700, 'end')
        page.text(left+417, 597, 'Above direct', 15, SOFT, 700, 'end')
        for i, k in enumerate(KEYS):
            y = 634+40*i
            z = info['by_method'][m][k]
            page.dot(left+30, y-5, i, 4.5)
            page.text(left+45, y, ('Held', 'Active update', 'Full redesign')[i], 16, INK, 600)
            page.text(left+304, y, f"{z['median']:.4f}", 16, INK, 600, 'end')
            page.text(left+414, y, f"{z['above']} / 120", 16, COLORS[i], 700, 'end')
    page.text(42, 788, 'The dashed line marks equal performance. The horizontal axis lists configuration IDs in sweep order. It is not a physical scale.', 17, INK)
    page.text(42, 820, 'Held policies keep the old deterministic beams or fast-matching coefficients, with common power reduction if needed.', 17, SOFT)
    page.text(42, 850, 'An active update reoptimizes transmission at the old RIS phases. The final design optimizes both the RIS and the transmit policy.', 17, SOFT)
    return page.result()


def products(root=HERE, historical=COOP/'updated'):
    result = study(root, historical)
    text = result['curves']
    _, summary = summarize(text)
    summary['max_dense_error'] = result['maximum_error']
    return {'transfer.csv': text, 'transfer.json': summary, 'transfer.svg': draw(text)}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root', type=Path, default=HERE)
    cli.add_argument('--previous', type=Path, default=COOP/'updated')
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    emit(args.out, products(args.root, args.previous))
