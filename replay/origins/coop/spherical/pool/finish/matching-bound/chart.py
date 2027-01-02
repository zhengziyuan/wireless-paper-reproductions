"""Plot or verify the 96 MR-TTS architecture comparisons using public CSV."""
from pathlib import Path
from html import escape
import argparse
import csv
import math
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
NAVY = '#102F43'
BLUE = '#115B91'
OCHRE = '#B54A18'
GRAY = '#41586B'
LINE = '#D9E3E8'
PAPER = '#FFFFFF'
PALE = '#F3F7F8'
TEAL = '#007763'
AXES = [
    (0, 1.25, (1, 2, 3, 4, 5, 6, 7)),
    (0, 2.5, (.4, .5, .6, .7, .8, .9, 1)),
    (20, 1.25, (10, 12, 14, 16, 18, 20, 22)),
    (20, 2.5, (.7, .8, .9, 1, 1.1, 1.2, 1.3, 1.4)),
]


def require(ok, why):
    if not ok:
        raise ValueError(why)


def text(x, y, t, size, ink=GRAY, align='start', weight=400):
    return (f'<text x="{x}" y="{y}" font-size="{size}" fill="{ink}" text-anchor="{align}" '
            f'font-weight="{weight}">{escape(t)}</text>')


def line(x1, y1, x2, y2, color=LINE, width=1., name=''):
    marker = f' id="{name}"' if name else ''
    return (f'<line{marker} x1="{x1:.5f}" y1="{y1:.5f}" x2="{x2:.5f}" y2="{y2:.5f}" '
            f'stroke="{color}" stroke-width="{width}"/>')


def box(x, y, w, h, color):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>'


def dot(x, y, color, name):
    fill = PAPER if color == OCHRE else color
    return (f'<circle id="{name}" cx="{x:.5f}" cy="{y:.5f}" r="4" '
            f'fill="{fill}" stroke="{color}" stroke-width="2"/>')

def chart(rows):
    page = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1500" height="1060" viewBox="0 0 1500 1060" '
        'role="img" aria-labelledby="heading details" font-family="Segoe UI, Arial, sans-serif" '
        'stroke-linejoin="round" stroke-linecap="round">',
        '<title id="heading">Bounds on the three-to-one LEO minimum SINR ratio</title>',
        '<desc id="details">Points show ratios for feasible MR-TTS designs. '
        'Each interval bounds the ratio after optimizing both systems over all phases and powers. '
        'Ratios above one favor three spacecraft. Each panel has its own linear scale.</desc>',
        box(0, 0, 1500, 1060, PALE), box(0, 0, 1500, 6, TEAL),
        text(40, 40, 'COOPERATIVE DOWNLINK    /    MR-TTS', 16, TEAL, weight=700),
        text(1460, 40, 'OPTIMIZATION BOUNDS    /    96 PAIRS', 16, GRAY, 'end', 700),
        text(40, 83, 'The single-spacecraft array can change which design wins', 34, NAVY, weight=700),
        text(40, 117, 'Minimum linear SINR ratio   =   three spacecraft at 50 W each   /   one at 150 W'
             '      ·      Six users      ·      25 control phases per user', 19),
        line(43, 153, 81, 153, BLUE, 2.5), dot(62, 153, BLUE, 'example-a'),
        text(94, 159, '6 x 8 array', 17, NAVY, weight=700),
        line(232, 153, 270, 153, OCHRE, 2.5), dot(251, 153, OCHRE, 'example-b'),
        text(283, 159, '4 x 12 array', 17, NAVY, weight=700),
        line(467, 141, 467, 163, GRAY, 2), line(460, 141, 474, 141, GRAY, 2),
        line(460, 163, 474, 163, GRAY, 2),
        text(488, 159, 'Vertical bars bound the optimum ratio', 17),
        text(1460, 159, 'Above 1 favors three spacecraft', 17, TEAL, 'end', 700)
    ]
    for idx, (leo, latitude, ticks) in enumerate(AXES):
        left = 34+728*(idx % 2)
        top = 182+386*(idx//2)
        page.extend([box(left, top, 704, 370, PAPER),
                     text(left+23, top+35, 'ABCD'[idx], 21, TEAL, weight=700),
                     text(left+62, top+35, f'LEO K = {leo} dB', 21, NAVY, weight=700),
                     text(left+680, top+35, f'Single LEO latitude {latitude:g} deg', 18, GRAY, 'end')])
        def x(t):
            return left+83+(t-.01)*5300
        def y(v):
            return top+302-236*(v-ticks[0])/(ticks[-1]-ticks[0])
        for v in ticks:
            col = TEAL if v == 1 else LINE
            page.extend([line(left+61, y(v), left+688, y(v), col, 1.8 if v == 1 else 1.),
                         text(left+49, round(y(v)+5, 4), format(v, 'g'), 16,
                              TEAL if v == 1 else GRAY, 'end')])
        for t in range(1, 13):
            page.append(text(round(x(t/100)), top+327, format(t/100, '.2f'), 15, GRAY, 'middle'))
        page.append(text(left+365, top+355, 'Protected-station limit / receiver noise', 16, GRAY, 'middle'))
        for shape, color in [(6, BLUE), (4, OCHRE)]:
            records = sorted((r for r in rows if int(r['leo_dB']) == leo and float(r['latitude']) == latitude
                              and int(r['rows']) == shape), key=lambda r: float(r['limit']))
            require(len(records) == 12, 'twelve thresholds per trace')
            vertices = [(x(float(r['limit'])), y(float(r['nominal_ratio']))) for r in records]
            path = ' '.join(f'{a:.5f},{b:.5f}' for a, b in vertices)
            page.append(f'<polyline id="curve-{idx}-{shape}" points="{path}" fill="none" '
                        f'stroke="{color}" stroke-width="2.3"/>')
            for r, (a, b) in zip(records, vertices):
                lo, hi = y(float(r['ratio_low'])), y(float(r['ratio_high']))
                require(top+66 <= hi <= b <= lo <= top+302, 'interval clipping')
                label = r['single']
                page.extend([line(a, hi, a, lo, color, 2., 'range-'+label),
                             line(a-7, hi, a+7, hi, color, 2., 'high-'+label),
                             line(a-7, lo, a+7, lo, color, 2., 'low-'+label),
                             dot(a, b, color, 'point-'+label)])
    page.extend([text(43, 980, 'Lines join feasible designs. A narrow bound can fit within a marker.'
                      '   Each panel has its own linear scale.', 17),
                 text(43, 1012, 'All 96 pairs separate. Three spacecraft win 60 pairs. One spacecraft wins 36,'
                      ' including the 6 x 8 cases in panel D.', 18, NAVY, weight=700),
                 text(43, 1041, 'RIS-to-user K = 10 dB. Both ends of each orbital path use finite-distance phases.'
                      '   The intervals describe optimization uncertainty.', 16),
                 '</svg>', ''])
    return '\n'.join(page)

def read(name, tables=HERE):
    with (tables/name).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def check(svg, rows):
    root = ET.fromstring(svg)
    tags = [e for e in root if 'id' in e.attrib]
    by_id = {e.get('id'): e for e in tags}
    require(len(tags) == len(by_id) and len(rows) == 96, 'unique plotted keys')
    require(len(by_id) == 4+8+4*96, 'plot primitive count')
    first = 0
    limits = [(1., 7.), (.4, 1.), (10., 22.), (.7, 1.4)]
    for row in rows:
        who = row['single']
        x = int(who[1:])
        i = 2*(x//48)+(x//2)%2
        k = x//4%12
        shape = (6, 4)[x%2]
        require(int(row['rows']) == shape and float(row['latitude']) == 1.25*(i%2+1)
                and int(row['leo_dB']) == 20*(i//2), 'case metadata')
        require(abs(float(row['limit'])-(k+1)*.01) < 1.e-12, 'threshold')
        lo, hi = limits[i]
        base = 484+386*(i//2)
        point, bar = by_id['point-'+who], by_id['range-'+who]
        curve = by_id[f'curve-{i}-{shape}']
        cx, cy = map(float, curve.get('points').split()[k].split(','))
        require(point.get('stroke') == curve.get('stroke') == bar.get('stroke') ==
                (BLUE if shape == 6 else OCHRE), 'line color')
        xx = 117+728*(i%2)+53*k
        require(all(abs(v-xx) < 1.e-8 for v in (cx, float(point.get('cx')),
            float(bar.get('x1')), float(bar.get('x2')))), 'horizontal coordinate')
        require(abs(float(point.get('cy'))-cy) < 1.e-8, 'nominal ordinate')
        ys = [cy, float(bar.get('y1')), float(bar.get('y2'))]
        for v, key in zip(ys, ('nominal_ratio', 'ratio_high', 'ratio_low')):
            value = lo+(base-v)*(hi-lo)/236.
            require(math.isclose(value, float(row[key]), abs_tol=3.e-7), 'vertical coordinate')
        for label, v in zip(('high-', 'low-'), ys[1:]):
            head = by_id[label+who]
            require(float(head.get('y1')) == float(head.get('y2')) == v and
                    float(head.get('x1')) == xx-7 and float(head.get('x2')) == xx+7, 'end cap')
        a, b = float(row['ratio_low']), float(row['ratio_high'])
        require(a > 1. or b < 1., 'overlap with parity')
        first += a > 1.
    require(first == 60, 'architecture counts')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tables', type=Path, default=HERE, help='directory with refined.csv')
    p.add_argument('--out', type=Path, help='new SVG file')
    a = p.parse_args()
    rows = read('refined.csv', a.tables)
    svg = chart(rows)
    target = a.out or HERE/'architecture-bounds.svg'
    if a.out:
        with a.out.open('x', encoding='utf8', newline='') as f:
            f.write(svg)
    actual = target.read_bytes().decode('utf8')
    check(actual, rows)
    require(actual == svg, 'figure content')
    print('96 nominal ratios and 192 interval ends verified')


if __name__ == '__main__':
    main()
