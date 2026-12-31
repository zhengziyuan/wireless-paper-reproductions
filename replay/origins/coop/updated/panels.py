"""Vector panels using only the revised sweep and the two local clocks."""
from html import escape
import math

from clean_model import need
from clean_timing import TIMED


W, H = 1440, 940
INK, SOFT, GRID = '#132e3c', '#425b66', '#dce5e6'
SEA, BLUE, ORANGE, IRIS, MUTED = '#007367', '#175baf', '#a94910', '#7648aa', '#526672'
AP = (SEA, '', 'dot')
BASE = (MUTED, '7 5', 'square')
PA = (BLUE, '9 4', 'diamond')
STAT = (IRIS, '', 'square')
TWO = (ORANGE, '', 'triangle')

HEADINGS = {
    2: 'Transmit power under strong line-of-sight conditions',
    3: 'Transmit power with equal specular and diffuse power',
    4: 'Ground-terminal protection at a 20 dB satellite factor',
    5: 'Ground-terminal protection at a 0 dB satellite factor',
    6: 'RIS size at a 20 dB satellite factor',
    7: 'RIS size at a 0 dB satellite factor',
    8: 'Terrestrial fading at a 0 dB satellite factor',
    9: 'Terrestrial fading at a 10 dB satellite factor',
    10: 'Terrestrial fading at a 20 dB satellite factor',
    11: 'How satellite placement and aperture shape affect fairness',
    12: 'Sum spectral efficiency for the same phase and beam designs',
    13: 'Measured processing time per call',
}


def number(x):
    return f'{x:.3g}'


class Sheet:
    def __init__(self, fig, note, detail):
        self.items = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
            'role="img" aria-labelledby="heading information" font-family="Arial, Liberation Sans, sans-serif" '
            'stroke-linejoin="round" stroke-linecap="round">',
            f'<title id="heading">Figure {fig}. {escape(HEADINGS[fig])}</title>',
            f'<desc id="information">{escape(note+" "+detail)}</desc>']
        self.rect(0, 0, W, H, '#f4f7f7')
        self.rect(0, 0, W, 7, SEA)
        self.text(46, 43, f'FIGURE {fig:02d}     /     COOPERATIVE SATELLITE DOWNLINK', 15, SEA, 700)
        self.text(1394, 43, 'SIGNED DIRECTIONS     /     SIX TERMINALS', 15, SOFT, 700, 'end')
        self.text(46, 88, HEADINGS[fig], 34, INK, 700)
        self.text(46, 120, note, 18, SOFT)
        self.text(46, 918, detail, 16, SOFT)

    def text(self, x, y, value, size=16, color=INK, weight=400, anchor='start'):
        self.items.append(f'<text x="{x:g}" y="{y:g}" font-size="{size}" fill="{color}" '
                          f'font-weight="{weight}" text-anchor="{anchor}">{escape(str(value))}</text>')

    def rect(self, x, y, w, h, color, radius=0):
        self.items.append(f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" '
                          f'fill="{color}" rx="{radius:g}"/>')

    def line(self, a, b, c, d, color=GRID, width=1., dash=''):
        extra = f' stroke-dasharray="{dash}"' if dash else ''
        self.items.append(f'<line x1="{a:.3f}" y1="{b:.3f}" x2="{c:.3f}" y2="{d:.3f}" '
                          f'stroke="{color}" stroke-width="{width}"{extra}/>')

    def mark(self, x, y, style, title=None):
        color, _, symbol = style
        if title:
            self.items.append(f'<g><title>{escape(title)}</title>')
        self.items.append(f'<g transform="translate({x:.3f},{y:.3f})" stroke="{color}" '
                          'stroke-width="1.9" fill="#fff">')
        self.items.append(dict(dot='<circle r="3.6"/>',
                               square='<rect x="-3.3" y="-3.3" width="6.6" height="6.6"/>',
                               triangle='<polygon points="0,-4.2 4,3.1 -4,3.1"/>',
                               diamond='<polygon points="0,-4.3 4.3,0 0,4.3 -4.3,0"/>')[symbol])
        self.items.append('</g>')
        if title:
            self.items.append('</g>')

    def key(self, x, y, style, label):
        col, dash, _ = style
        self.line(x, y-5, x+30, y-5, col, 2.4, dash)
        self.mark(x+15, y-5, style)
        self.text(x+39, y, label, 16, INK, 600)

    def result(self):
        return '\n'.join([*self.items, '</svg>', ''])


def ticks_for(fig):
    if fig < 4:
        return list(range(0, 16 if fig == 2 else 19, 3)), 'Power per satellite (dBW)'
    if fig in (6, 7):
        return [5, 15, 25, 35, 45], 'Subsurfaces per RIS'
    if 8 <= fig <= 10:
        return list(range(-12, 31, 6)), 'RIS-to-terminal Rician factor (dB)'
    return [.01, .03, .06, .09, .12], 'Protected-terminal limit / noise power'


def ceiling(values):
    peak = max(values)
    unit = 10**math.floor(math.log10(peak/5))
    for step in (1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12):
        if 5*unit*step > 1.015*peak:
            return 5*unit*step
    raise ValueError('power scale')


def card(j):
    return 40+690*(j % 2), 181+357*(j//2)


def chart(page, fig, slot, title, top, series, legends):
    x, y = card(slot)
    page.rect(x, y, 670, 340, '#ffffff', 12)
    page.text(x+22, y+32, title, 21, INK, 700)
    if legends:
        for j, (key, style, _) in enumerate(series):
            page.key(x+24+208*j, y+62, style, key)
    left, right = x+66, x+638
    bottom, upper = y+273, y+(83 if legends else 56)
    xt, caption = ticks_for(fig)
    X = lambda a: left+(right-left)*(a-xt[0])/(xt[-1]-xt[0])
    Y = lambda b: bottom-(bottom-upper)*b/top
    for i in range(6):
        v = top*i/5
        page.line(left, Y(v), right, Y(v), '#a8babc' if not i else GRID)
        page.text(left-12, Y(v)+5, f'{v:g}', 15, SOFT, anchor='end')
    for v in xt:
        page.line(X(v), bottom, X(v), bottom+5, SOFT)
        page.text(X(v), bottom+23, f'{v:g}', 15, SOFT, anchor='middle')
    page.text((left+right)/2, y+323, caption, 16, SOFT, anchor='middle')
    for key, style, values in series:
        color, dash, _ = style
        pts = sorted((q['x'], q['value']) for q in values)
        need(pts and len(pts) == len(set(t for t, _ in pts)) and pts[0][0] == xt[0]
             and pts[-1][0] == xt[-1], 'panel grid')
        need(all(0. <= v <= top for _, v in pts), 'visible ordinate')
        path = ' '.join(f'{X(t):.3f},{Y(v):.3f}' for t, v in pts)
        extra = f' stroke-dasharray="{dash}"' if dash else ''
        page.items.append(f'<polyline points="{path}" fill="none" stroke="{color}" '
                          f'stroke-width="2.6"{extra}/>')
        for t, v in pts:
            page.mark(X(t), Y(v), style, f'{key} · {t:g} · {v:.7g}')


def strategies(fig, data):
    spec = data[0]
    if fig < 4:
        detail = f"Satellite and terrestrial Rician factors {spec['leo_db']} dB   ·   25 subsurfaces   ·   GT limit 0.06"
    elif fig < 6:
        detail = '50 W per satellite   ·   25 subsurfaces   ·   Terrestrial factor 10 dB'
    elif fig < 8:
        detail = '50 W per satellite   ·   Terrestrial factor 10 dB   ·   GT limit 0.06'
    else:
        detail = '50 W per satellite   ·   25 subsurfaces   ·   GT limit 0.06'
    page = Sheet(fig, detail,
                 'AO alternates beams and phases. PA reuses the adaptive phases. TS designs phases in two stages. Each direct baseline omits the RIS.')
    page.text(46, 159, 'Minimum SINR   /   Linear scale shared across the four panels', 18, INK, 700)
    page.text(1394, 159, 'Three satellites   ·   16 antennas each', 17, SOFT, anchor='end')
    groups = [
        ('Adaptive precoding', [('Direct', BASE, 'AP-NoRIS'), ('RIS · AO', AP, 'AP-AO')]),
        ('Statistical matching', [('Direct', BASE, 'MR-S-NoRIS'), ('RIS · PA', PA, 'MR-S-PA'),
                                  ('RIS · TS', STAT, 'MR-S-TS')]),
        ('Two-timescale matching', [('Direct', BASE, 'MR-TTS-NoRIS'), ('RIS · PA', PA, 'MR-TTS-PA'),
                                    ('RIS · TS', TWO, 'MR-TTS-TS')]),
        ('RIS designs together', [('Adaptive · AO', AP, 'AP-AO'), ('Statistical · TS', STAT, 'MR-S-TS'),
                                  ('Two-timescale · TS', TWO, 'MR-TTS-TS')])]
    top = ceiling(q['value'] for q in data)
    for j, (title, series) in enumerate(groups):
        curves = [(key, style, [q for q in data if q['scheme'] == label]) for key, style, label in series]
        chart(page, fig, j, title, top, curves, True)
    return page.result()


def layouts(fig, data):
    note = ('Minimum SINR, linear units' if fig == 11 else 'Sum of the six user rates, bit/s/Hz')
    page = Sheet(fig, note+'   ·   48 transmit elements and 150 W total   ·   Terrestrial factor 10 dB',
                 'Three satellites each use a 4 × 4 array. The single-satellite cases vary latitude and the row-by-column arrangement of all 48 elements.')
    specs = [('Three satellites', AP, 0, 4), ('1.25° · 6 × 8', (BLUE, '', 'dot'), 1.25, 6),
             ('1.25° · 4 × 12', (BLUE, '8 5', 'square'), 1.25, 4)]
    if fig == 11:
        specs.extend([('2.5° · 6 × 8', (ORANGE, '', 'triangle'), 2.5, 6),
                      ('2.5° · 4 × 12', (ORANGE, '8 5', 'diamond'), 2.5, 4)])
    for k, (key, style, _, _) in enumerate(specs):
        page.key(48+265*k, 160, style, key)
    top = ceiling(d['value'] for d in data)
    for j, method in enumerate(('AP-AO', 'MR-TTS-TS')):
        for k, db in enumerate((0, 20)):
            d = [q for q in data if q['leo_db'] == db and q['scheme'] == method]
            title = ('Adaptive AO' if j == 0 else 'Two-timescale TS')+f'   /   {db} dB satellite factor'
            curves = [(key, style, [q for q in d if q['latitude'] == lat and q['rows'] == rows])
                      for key, style, lat, rows in specs]
            chart(page, fig, 2*j+k, title, top, curves, False)
    return page.result()


def timing(data):
    page = Sheet(13, 'Median and range of five timed groups per method   ·   One phase start   ·   Logarithmic axis in milliseconds',
                 'Each group lasts at least 0.5 s on both clocks. Times exclude channel setup and precomputed inputs. Local results depend on hardware and load.')
    page.key(48, 160, (BLUE, '', 'dot'), 'Wall time')
    page.key(270, 160, (ORANGE, '', 'square'), 'Process CPU time')
    page.text(1394, 160, 'Both Rician factors 10 dB   ·   GT limit 0.06', 17, SOFT, anchor='end')
    low = min(min(r['wall_min_ms'], r['cpu_min_ms']) for r in data)
    high = max(max(r['wall_max_ms'], r['cpu_max_ms']) for r in data)
    need(0 < low <= high, 'positive clock times')
    a, b = math.floor(math.log10(low)), math.ceil(math.log10(high))
    names = ['Three satellites   /   25 subsurfaces', 'Three satellites   /   15 subsurfaces',
             'One satellite   /   6 × 8 array   /   25 subsurfaces',
             'One satellite   /   4 × 12 array   /   25 subsurfaces']
    for i in range(4):
        x, y = card(i)
        page.rect(x, y, 670, 340, '#fff', 12)
        page.text(x+18, y+32, names[i], 20, INK, 700)
        X = lambda t: x+152+333*(math.log10(t)-a)/(b-a)
        page.text(x+18, y+63, 'Method', 15, SOFT, 600)
        page.text(x+568, y+63, 'Wall', 15, BLUE, 700, 'end')
        page.text(x+646, y+63, 'CPU', 15, ORANGE, 700, 'end')
        for db in range(a, b+1):
            v = 10.**db
            page.line(X(v), y+72, X(v), y+307)
            page.text(X(v), y+63, f'{v:g}', 15, SOFT, anchor='middle')
        grid = {r['scheme']: r for r in data if r['layout'] == i}
        for j, name in enumerate(TIMED):
            r = grid[name]
            mid = y+91+39*j
            page.text(x+18, mid+5, name, 16, INK, 600)
            for c, clock in enumerate(('wall', 'cpu')):
                lo, md, hi = (r[clock+'_'+k+'_ms'] for k in ('min', 'median', 'max'))
                col = (BLUE, ORANGE)[c]
                yy = mid+11*c-5.5
                page.line(X(lo), yy, X(hi), yy, col, 2.1)
                for t in (lo, hi):
                    page.line(X(t), yy-3, X(t), yy+3, col, 1.6)
                page.mark(X(md), yy, (col, '', ('dot', 'square')[c]),
                          f'{name} · {clock} · {md:.5g} ms per call')
                page.text(x+568+78*c, mid+5, number(md), 16, col, 600, 'end')
        page.text(x+18, y+325, 'Time per call (ms)', 15, SOFT)
    return page.result()


def draw(data, clocks):
    files = {}
    for g in range(2, 13):
        part = [r for r in data if r['figure'] == g]
        files[f'figure-{g:02d}.svg'] = strategies(g, part) if g < 11 else layouts(g, part)
    files['figure-13.svg'] = timing(clocks)
    return files
