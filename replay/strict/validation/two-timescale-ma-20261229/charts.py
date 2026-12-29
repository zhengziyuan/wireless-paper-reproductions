"""Build the original comparison charts using only released numeric tables."""
from html import escape
from math import ceil
from pathlib import Path
import json
from power import ROOT, DBM, METHODS
from read_mrt import coordinate

INK = '#162E43'
GRAY = '#526678'
TEAL = '#00746D'
ORANGE = '#BA4321'
BLUE = '#315B9C'
PAPER = '#FFFFFF'


class Chart:
    def __init__(self, title, subtitle, height):
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1080 {height}" width="1080" height="{height}">',
            f'<title>{escape(title)}</title><desc>{escape(subtitle)}</desc>',
            f'<rect width="1080" height="{height}" fill="white"/>',
            '<g font-family="Segoe UI,Arial,sans-serif">',
        ]
        self.label(36, 44, title, 28, weight=700)
        self.label(37, 72, subtitle, 15, color=GRAY)

    def label(self, x, y, label, size=13, color=INK, anchor='start', weight=400):
        self.parts.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" '
                          f'fill="{color}" font-weight="{weight}">{escape(str(label))}</text>')

    def line(self, points, color, width=2, dash=''):
        data = ' '.join(f'{x:.2f},{y:.2f}' for x, y in points)
        d = f' stroke-dasharray="{dash}"' if dash else ''
        self.parts.append(f'<polyline points="{data}" stroke="{color}" stroke-width="{width}"{d} '
                          'stroke-linejoin="round" fill="none"/>')

    def dot(self, x, y, color, r=3.5):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')

    def axes(self, left, top, w, h, xvals, yvals, title):
        X = lambda x: left+w*(x-xvals[0])/(xvals[-1]-xvals[0])
        Y = lambda y: top+h-h*(y-yvals[0])/(yvals[-1]-yvals[0])
        self.label(left, top-14, title, 16, weight=650)
        for y in yvals:
            self.line([(left, Y(y)), (left+w, Y(y))], '#DEE6EB', 1)
            self.label(left-11, Y(y)+4, y, 12, GRAY, 'end')
        for x in xvals:
            self.label(X(x), top+h+19, x, 12, GRAY, 'middle')
        self.line([(left, top), (left, top+h), (left+w, top+h)], '#99AEBB', 1)
        return X, Y

    def legend(self, x, y, color, label, dash=''):
        self.line([(x, y), (x+32, y)], color, 3, dash)
        self.label(x+41, y+5, label, 15)

    def finish(self):
        return '\n'.join(self.parts+['</g></svg>', ''])


def power_curves():
    values = json.loads((ROOT/'power-rows.json').read_text('utf8'))
    height = 1274
    c = Chart('Transmit power and sum rate',
              'Figures 5 and 6    /    Power in dBm    /    Sum rate in bit/s/Hz    /    100 geometries × 1,000 draws per point', height)
    c.legend(38, 105, ORANGE, 'Source EPS markers', '5 5')
    c.legend(313, 105, TEAL, 'Python mean')
    c.legend(527, 105, BLUE, 'MATLAB mean')
    c.label(1032, 110, 'The two means nearly overlap.', 14, GRAY, 'end')
    for j, f in enumerate((5, 6)):
        left = 77+513*j
        c.label(left, 156, f'Figure {f}     κ = '+('100' if f == 5 else '6'), 21, INK, weight=700)
        for i, method in enumerate(METHODS):
            subset = [v for v in values if v['figure'] == f and v['method'] == method]
            p, m = [[v for v in subset if v['lane'] == lane] for lane in ('python', 'matlab')]
            assert [r['dbm'] for r in p] == list(DBM)
            peak = max(max(v['mean'], v['reference']) for v in subset)
            step = max(2, ceil(peak/4))
            X, Y = c.axes(left, 211+207*i, 425, 126, DBM, list(range(0, step*4+1, step)), method)
            c.label(left+425, 197+207*i, f"Max. gap {max(abs(v['signed']) for v in subset):.3f}",
                    13, GRAY, 'end')
            c.line([(X(z['dbm']), Y(z['reference'])) for z in p], ORANGE, 2, '5 5')
            c.line([(X(z['dbm']), Y(z['mean'])) for z in p], TEAL, 3)
            for z, t in zip(p, m):
                c.dot(X(z['dbm']), Y(z['reference']), ORANGE)
                c.dot(X(t['dbm']), Y(t['mean']), BLUE)
    c.label(38, 1240, 'Each gap is the largest absolute discrepancy across both languages and all nine power settings.', 15, GRAY)
    return c.finish()



def convergence():
    c = Chart('Convergence at the plotted sweep indices',
              'Figures 3 and 4    /    Rate in bit/s/Hz    /    Sweep 0 is the initial lattice    /    Reference indices are unshifted', 1040)
    c.legend(38, 106, TEAL, 'Reconstructed MC')
    c.legend(291, 106, BLUE, 'Design objective')
    c.legend(520, 106, ORANGE, 'Graphical MC')
    c.legend(769, 106, GRAY, 'Graphical surrogate')
    rgb = json.loads((ROOT/'fig03'/'readings.json').read_text('utf8'))['strokes']
    vec = json.loads((ROOT/'fig04'/'reference.json').read_text('utf8'))['reference']
    for j, kind in enumerate(('MRT', 'ZF')):
        f = 3+j
        for i, k in enumerate((6, 100)):
            z = json.loads((ROOT/f'fig{f:02d}'/f'kappa-{k}.json').read_text('utf8'))['python']
            ys = list(range(5, 21, 3)) if f == 3 else list(range(10, 36, 5))
            X, Y = c.axes(73+510*j, 185+393*i, 433, 294, list(range(0, 601, 100)), ys,
                          f'Figure {f}      {kind}      κ = {k}')
            for prefix, primary, secondary in [('actual_ergodic', TEAL, ORANGE), ('surrogate', BLUE, GRAY)]:
                key = prefix+'_kappa'+str(k)
                x, y = coordinate(rgb[key]) if f == 3 else vec[key]
                assert all(ys[0] <= v <= ys[-1] for v in list(y)+z[key][:601])
                c.line([(X(x0), Y(y0)) for x0, y0 in enumerate(z[key][:601])], primary, 2.6)
                if f == 3:
                    for a, b in zip(x, y):
                        c.dot(X(a), Y(b), secondary, 1.15)
                else:
                    c.line([(X(a), Y(b)) for a, b in zip(x, y)], secondary, 2, '6 4' if prefix == 'surrogate' else '')
    c.label(38, 940, 'Figure 3 shows the visible raster columns only. Figure 4 uses the four 600-point EPS series.', 15)
    c.label(38, 966, 'Reconstructed lines show Python. MATLAB differs by at most 0.00000033 across all stored mean trajectories.', 15)
    c.label(38, 992, 'Each trajectory uses all 100 geometries. A finished geometry contributes its last value to subsequent means.', 15, GRAY)
    return c.finish()


if __name__ == '__main__':
    for name, method in [('power', power_curves), ('convergence', convergence)]:
        assert method() == (ROOT/(name+'.svg')).read_text('utf8')
        print('Checked', name)

