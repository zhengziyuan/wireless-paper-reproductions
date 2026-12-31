"""Draw numeric comparisons from the public table. Requires only the standard library."""
from collections import defaultdict
from html import escape
from pathlib import Path
import csv
import json
import math

NAVY = '#10344b'
BLUE = '#355dad'
GREEN = '#007766'
ORANGE = '#b34622'
GOLD = '#9b5f00'
VIOLET = '#7152a2'
GRAY = '#657885'
LIGHT = '#f1f6f8'
RULE = '#d4e1e7'
HERE = Path(__file__).resolve().parent


class Canvas:
    def __init__(self, w, h, title, note):
        self.parts = [f'<svg xmlns="http' + f'://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
                      f'<title>{escape(title)}</title><desc>{escape(note)}</desc>',
                      '<g font-family="DejaVu Sans,Arial,sans-serif">']
        self.box(0, 0, w, h, 'white')
        self.box(32, 27, 8, 51, GREEN)
        self.label(54, 47, title, 26, bold=True)
        self.label(55, 76, note, 15, GRAY)

    def label(self, x, y, s, size=14, color=NAVY, anchor='start', bold=False):
        self.parts.append(f'<text x="{x:g}" y="{y:g}" font-size="{size}" fill="{color}" '
                          f'font-weight="{700 if bold else 400}" text-anchor="{anchor}">{escape(str(s))}</text>')

    def box(self, x, y, w, h, color, radius=0):
        self.parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
                          f'rx="{radius}" fill="{color}"/>')

    def line(self, xy, color=RULE, width=1, dash='none'):
        pts = ' '.join(f'{x:.2f},{y:.2f}' for x, y in xy)
        self.parts.append(f'<polyline points="{pts}" stroke="{color}" stroke-width="{width:g}" '
                          f'stroke-dasharray="{dash}" fill="none" stroke-linejoin="round"/>')

    def dot(self, x, y, color, size=3, hollow=False):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{size:g}" stroke="{color}" '
                          f'stroke-width="1.5" fill="{"white" if hollow else color}"/>')

    def legend(self, x, y, label, color, dash='none', open_circle=False):
        self.line([(x, y), (x+32, y)], color, 2.6, dash)
        if open_circle:
            self.dot(x+16, y, color, 3.3, True)
        self.label(x+41, y+4.8, label, 14, color, bold=True)

    def finish(self):
        return '\n'.join(self.parts+['</g></svg>\n'])


def top(y):
    unit = 10**math.floor(math.log10(y))
    return math.ceil(2*y/unit*.999999+0.05)*unit/2


def axes(p, x, y, w, h, a, b, ceiling, labels, ticks=2, scale=float):
    def project(v, t):
        return x + w*(scale(v)-scale(a))/(scale(b)-scale(a)), y + h*(1.-t/ceiling)
    for i in range(ticks+1):
        t = ceiling*i/ticks
        xx, yy = project(a, t)
        p.line([(x, yy), (x+w, yy)], RULE if i else GRAY)
        p.label(xx-10, yy+4.5, f"{t:.3g}", 12, GRAY, 'end')
    for v in labels:
        xx, yy = project(v, 0.)
        p.line([(xx, yy), (xx, yy+4)], GRAY)
        p.label(xx, yy+20, f'{v:g}', 12, GRAY, 'middle')
    return project


def panel_title(g):
    if g < 4:
        return 'LEO power', 'Power per satellite (W, log₂ scale)'
    if g < 6:
        return 'Protected terminal', 'Aggregate interference limit / noise'
    if g < 8:
        return 'Reflecting area', 'Subsurfaces per user'
    if g < 11:
        return 'Ground channel', 'RIS–user Rician factor (dB)'
    return ('Architectures' if g == 11 else 'Sum rate'), 'Aggregate interference limit / noise'


def series(g):
    if g < 11:
        return [(k, k) for k in ('AP-NoRIS', 'AP-AO', 'MR-S-PA', 'MR-S-TS',
                                 'MR-S-NoRIS', 'MR-TTS-NoRIS', 'MR-TTS-PA', 'MR-TTS-TS')]
    output = []
    for off in ((0, 1.25, 2.5) if g == 11 else (0, 1.25)):
        name = 'MSC' if not off else f'SST {off}°'
        group = 'S' if off else 'M'
        for scheme in ('AP', 'MR'):
            for db in (0, 20):
                if g == 11:
                    k = 'AP' if scheme == 'AP' else 'MR_TTS_TS'
                    label = f'{group}_{k}_kL{db}' + (f'_offset{off}' if off else '')
                else:
                    label = f'{group}-{scheme},{db}dB'
                output.append((label, f'{name} · {scheme} · {db} dB'))
    return output


def plot_panel(g, rows):
    title, metric = panel_title(g)
    groups = defaultdict(list)
    for z in rows:
        if int(z['figure']) == g:
            groups[z['series']].append(z)
    factors = {2:20, 3:0, 4:20, 5:0, 6:20, 7:0, 8:0, 9:10, 10:20}
    sub = 'Six terminals   /   ' + ('3 × 16 vs 1 × 48 antennas' if g >= 11
                                    else f'3 LEO satellites   /   Satellite factor {factors[g]} dB')
    sub += '   /   ' + ('Sum spectral efficiency (bit/s/Hz)' if g == 12 else 'Minimum SINR (linear)')
    nr = 3 if g == 11 else 2
    w, h = 1352, 225 + 245*nr
    p = Canvas(w, h, f'Fig. {g}    {title}', sub)
    p.legend(50, 114, 'Article reading', GRAY, '4 4', True)
    p.legend(288, 114, 'Recovered angles', BLUE, '6 4')
    p.legend(565, 114, 'Signed angles', GREEN)
    if g < 11:
        p.legend(808, 114, 'AP diversity with recovered angles', ORANGE, '2 4')
    else:
        p.legend(808, 114, 'MSC diversity', ORANGE, '2 4')
        p.legend(1030, 114, 'SST 4 × 12, recovered', VIOLET, '9 3')
    if g < 4:
        labels = [1, 2, 4, 8, 16, 32] + ([64] if g == 3 else [])
    elif 6 <= g <= 7:
        labels = [5, 15, 25, 35, 45]
    elif 8 <= g <= 10:
        labels = [-12, 0, 9, 21, 30]
    else:
        labels = [.01, .04, .08, .12]
    cap = top(max(float(z[k]) for group in groups.values() for z in group
                  for k in ('journal', 'base', 'signed', 'base_route', 'base_wide') if z.get(k) not in (None, '')))
    for i, (key, name) in enumerate(series(g)):
        a = sorted(groups[key], key=lambda z: int(z['ordinal']))
        x, y = 78+328*(i%4), 196+245*(i//4)
        p.box(x-45, y-46, 316, 232, LIGHT, 8)
        p.label(x-25, y-18, name, 16, bold=True)
        low, high = float(a[0]['x']), float(a[-1]['x'])
        xy = axes(p, x, y, 249, 144, low, high, cap, labels, ticks=4,
                  scale=math.log2 if g < 4 else float)
        for k, color, width, dash in [('journal', GRAY, 1.5, '4 4'),
                                      ('base', BLUE, 2.8, '6 4'),
                                      ('signed', GREEN, 2.4, 'none'),
                                      ('base_route', ORANGE, 2.6, '2 4'),
                                      ('base_wide', VIOLET, 2.2, '9 3')]:
            if a[0].get(k) in ('', None):
                continue
            coords = [xy(float(z['x']), float(z[k])) for z in a]
            p.line(coords, color, width, dash)
            if k == 'journal':
                for u, v in coords:
                    p.dot(u, v, color, 3.2, True)
            elif k == 'signed':
                for u, v in coords:
                    p.dot(u, v, color, 1.5)
    p.label(676, h-42, metric, 17, anchor='middle', bold=True)
    note = ('Dotted orange appears for multi-satellite AP and its PA transfers.' if g < 11
            else 'The SST angles use 6 × 8 antennas unless the 4 × 12 control is indicated.')
    p.label(676, h-14, 'One vertical scale per figure. '+note, 14, GRAY, 'middle')
    return p.finish()


def timing(data, historical, grouped=False):
    p = Canvas(1330, 710, 'Fig. 13    Computation time', 'Six terminals    /    LEO factor 10 dB    /    Ground factor 9 dB    /    One start per method')
    p.legend(40, 113, 'Wall time', GREEN)
    p.legend(221, 113, 'Process CPU time', ORANGE)
    note = ('Medians of five groups, each ≥ 0.5 s on both clocks' if grouped
            else 'New measurements use medians of five trials')
    p.label(1286, 118, note, 14, GRAY, 'end')
    methods = ('AP-NoRIS', 'AP-AO', 'MR-S-PA', 'MR-S-TS', 'MR-TTS-PA', 'MR-TTS-TS')
    for i, z in enumerate(data):
        s = z['config']
        J, N = (1, 48) if s['single'] else (3, 16)
        x = 30 + 432*i
        p.box(x, 143, 410, 454, LIGHT, 8)
        p.label(x+14, 175, f"{J} × {N} antennas    /    {s['cells']} cells", 17, bold=True)
        for j, (label, factor) in enumerate([("Published MATLAB, seconds", 1.), ("New Python kernels, ms", 1000.)]):
            a = []
            for method in methods:
                if j == 0:
                    q, = [r for r in historical if (r['J'], r['N'], r['M'], r['method']) == (J, N, s['cells'], method)]
                    a.append((q['total_seconds'], q['cpu_seconds']))
                else:
                    a.append([factor*t for t in z['methods'][method]['median']])
            extent = max(max(r) for r in a)
            y = 207 + 199*j
            p.label(x+14, y, label, 14, GRAY, bold=True)
            for k, (key, pair) in enumerate(zip(methods, a)):
                t = y + 26 + k*25
                p.label(x+14, t, key, 12, NAVY)
                for m, (c, value) in enumerate(zip((GREEN, ORANGE), pair)):
                    p.box(x+101, t-10 + m*8, max(.3, 172*value/extent), 6, c)
                    p.label(x+330 + m*64, t+1, f'{value:.3g}', 12, c, 'end', bold=True)
    if grouped:
        p.label(36, 634, 'Each group has its own scale. New times are per call after setup and one warm-up. See grouped.json for counts.', 15)
        p.label(36, 663, 'Hardware, software and solver differ. Timings exclude prerequisites such as the AP phases used for power allocation.', 15, GRAY)
    else:
        p.label(36, 634, 'Each group has its own scale. Rows show per-method time after setup. Dependencies are itemized in timings.json.', 15)
        p.label(36, 663, 'Zero CPU readings reflect timer resolution. Hardware, software and solver differ across the two measurements.', 15, GRAY)
    return p.finish()


def main_figure(rows):
    p = Canvas(1270, 828, 'Cooperative links under a shared interference limit',
               'Six terminals    /    Three LEO satellites    /    16 antennas each    /    Signed direction cosines    /    Minimum SINR')
    keys = [('AP-AO', 'AP-AO', GREEN, 'none'), ('MR-TTS-TS', 'MR-TTS-TS', ORANGE, 'none'),
            ('MR-S-TS', 'MR-S-TS', VIOLET, '3 3'), ('AP-NoRIS', 'AP direct', BLUE, '8 4'),
            ('MR-TTS-NoRIS', 'MR-TTS direct', GRAY, '4 5')]
    for j, (_, label, col, dash) in enumerate(keys):
        p.legend(48+j*221, 121, label, col, dash)
    for i, (g, title, labels) in enumerate([
            (4, 'A     LEO factor 20 dB', [.01, .04, .08, .12]),
            (5, 'B     LEO factor 0 dB', [.01, .04, .08, .12]),
            (6, 'C     LEO factor 20 dB', [5, 15, 25, 35, 45]),
            (7, 'D     LEO factor 0 dB', [5, 15, 25, 35, 45])]):
        x = 87+(i%2)*616
        y = 209+(i//2)*308
        p.box(x-51, y-52, 575, 289, LIGHT, 10)
        p.label(x-20, y-21, title, 17, bold=True)
        group = [q for q in rows if int(q['figure']) == g]
        cap = top(max(float(z['signed']) for z in group))
        draw = axes(p, x, y, 487, 176, labels[0], labels[-1], cap, labels, ticks=4)
        for name, _, color, dash in keys:
            points = [draw(float(z['x']), float(z['signed'])) for z in group if z['method'] == name]
            p.line(points, color, 2.7, dash)
            for a, b in points:
                p.dot(a, b, color, 2.6, 'NoRIS' in name)
        xlabel = 'Interference limit / noise' if i < 2 else 'Subsurfaces per user'
        p.label(x+230, y+221, xlabel, 14, GRAY, 'middle')
    p.label(37, 797, 'Ground factor 10 dB. The lower panels fix the interference limit at 0.06. Full comparisons include the power-allocation controls.', 15, GRAY)
    return p.finish()


def diagnostic(rows):
    p = Canvas(1270, 828, 'Single-satellite controls with 48 antennas',
               'Two-timescale matched beam    /    150 W    /    Recovered angles    /    Minimum SINR    /    Each panel has its own scale')
    keys = [('journal', 'Article reading', GRAY, '4 4'), ('base', 'TS · 6 × 8', GREEN, 'none'),
            ('base_joint', 'Joint · 6 × 8', ORANGE, '5 3'), ('base_wide', 'TS · 4 × 12', BLUE, '2 3')]
    for i, (_, label, color, dash) in enumerate(keys):
        p.legend(48+292*i, 119, label, color, dash, i == 0)
    for i, (db, off) in enumerate([(20, 1.25), (20, 2.5), (0, 1.25), (0, 2.5)]):
        x = 87+(i%2)*616
        y = 209+(i//2)*308
        p.box(x-51, y-52, 575, 289, LIGHT, 10)
        p.label(x-20, y-21, f'Offset {off}°    /    LEO factor {db} dB', 17, bold=True)
        key = f'S_MR_TTS_TS_kL{db}_offset{off}'
        a = [z for z in rows if int(z['figure']) == 11 and z['series'] == key]
        cap = top(max(float(z[k]) for z in a for k, _, _, _ in keys))
        draw = axes(p, x, y, 487, 176, .01, .12, cap, [.01, .04, .08, .12], ticks=4)
        for k, _, color, dash in keys:
            pts = [draw(float(z['x']), float(z[k])) for z in a]
            p.line(pts, color, 2.4, dash)
            for a0, b0 in pts:
                p.dot(a0, b0, color, 2.8 if k == 'journal' else 1.9, k == 'journal')
        p.label(x+230, y+221, 'Interference limit / noise', 14, GRAY, 'middle')
    p.label(37, 797, 'Joint starts at the better of PA and TS before reoptimizing. The 4 × 12 control tests aperture geometry separately.', 15, GRAY)
    return p.finish()


def figures(rows, times, old, grouped=None):
    out = {f'figure-{g:02d}.svg': plot_panel(g, rows) for g in range(2, 13)}
    if grouped is None:
        out['figure-13.svg'] = timing(times, old)
    else:
        out['figure-13-single.svg'] = timing(times, old)
        out['figure-13.svg'] = timing(grouped['measurements'], old, grouped=True)
    out['overview.svg'] = main_figure(rows)
    out['aperture.svg'] = diagnostic(rows)
    return out


if __name__ == '__main__':
    import argparse
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('directory', type=Path)
    out = cli.parse_args().directory
    with (HERE/'comparison.csv').open(encoding='utf8', newline='') as f:
        rows = list(csv.DictReader(f))
    t = json.loads((HERE/'timings.json').read_bytes())
    grouped = json.loads((HERE/'grouped.json').read_bytes())
    images = figures(rows, t['current'], t['prior'], grouped)
    out.mkdir(parents=True, exist_ok=False)
    for file, data in images.items():
        (out/file).write_bytes(data.encode('utf8'))
