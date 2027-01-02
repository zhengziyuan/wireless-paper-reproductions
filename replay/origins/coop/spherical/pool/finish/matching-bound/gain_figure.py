"""Show what signed starts change in the 24 low-K, high-latitude single-LEO tests."""
from pathlib import Path
import argparse
import xml.etree.ElementTree as ET
from chart import text, line, box, dot, read, require, HERE, NAVY, GRAY, BLUE, OCHRE, TEAL, PAPER, PALE


def figure(rows):
    picks = {r['case']: r for r in rows if r['case'].startswith('S')}
    traces = [[picks[f'S{u+4*k:03d}'] for k in range(12)] for u in (2, 3)]
    page = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1500" height="1040" viewBox="0 0 1500 1040" '
        'role="img" aria-labelledby="heading details" font-family="Segoe UI, Arial, sans-serif" '
        'stroke-linejoin="round" stroke-linecap="round">',
        '<title id="heading">Effect of signed initial reflection commands</title>',
        '<desc id="details">Single-spacecraft minimum SINR for all 24 tests at latitude 2.5 degrees '
        'and 0 dB LEO Rician factor. At a noise-normalized interference limit of 0.02, '
        'the 4 by 12 array improves from 2.71045 to 3.05149. Other settings are in the table.</desc>',
        box(0, 0, 1500, 1040, PALE), box(0, 0, 1500, 6, TEAL),
        text(40, 39, 'SINGLE LEO    /    MR-TTS', 16, TEAL, weight=700),
        text(1460, 39, 'SIGNED STARTS    /    24 SETTINGS', 16, GRAY, 'end', 700),
        text(40, 84, 'Reversing the initial reflection can improve the weakest link', 33, NAVY, weight=700),
        text(40, 119, 'Latitude 2.5 deg    ·    LEO K = 0 dB    ·    RIS-to-user K = 10 dB    ·    150 W'
             '    ·    Six users    ·    25 control phases per user', 19),
        line(47, 154, 85, 154, OCHRE, 2.3), dot(66, 154, OCHRE, 'before'),
        text(97, 160, 'Prior matched search', 17, NAVY, weight=700),
        line(345, 154, 383, 154, BLUE, 2.3), dot(364, 154, BLUE, 'after'),
        text(395, 160, 'Best after adding 64 sign patterns and refining three', 17, NAVY, weight=700),
        text(1460, 160, 'Both use the same power reserve', 17, GRAY, 'end')
    ]
    for panel, group in enumerate(traces):
        left = 34+728*panel
        page.extend([box(left, 184, 704, 379, PAPER),
                     text(left+24, 220, 'AB'[panel], 21, TEAL, weight=700),
                     text(left+60, 220, ('6 x 8', '4 x 12')[panel]+' array', 21, NAVY, weight=700),
                     text(left+680, 220, 'Minimum linear SINR', 18, GRAY, 'end')])
        def y(v):
            return 494-27*v
        for v in (0, 2, 4, 6, 8):
            page.extend([line(left+56, y(v), left+686, y(v)),
                         text(left+44, y(v)+5, str(v), 16, GRAY, 'end')])
        for k in range(12):
            page.append(text(left+83+53*k, 522, format((k+1)/100, '.2f'), 15, GRAY, 'middle'))
        page.append(text(left+365, 548, 'Protected-station limit / receiver noise', 16, GRAY, 'middle'))
        for field, color in [('matched', OCHRE), ('matched_best', BLUE)]:
            pairs = [(left+83+53*k, y(float(r[field]))) for k, r in enumerate(group)]
            path = ' '.join(f'{a:.5f},{b:.5f}' for a, b in pairs)
            page.append(f'<polyline id="trace-{panel}-{field}" points="{path}" fill="none" '
                        f'stroke="{color}" stroke-width="2.5"/>')
            for r, (a, b) in zip(group, pairs):
                require(251 <= b <= 494, 'clipped value')
                page.append(dot(a, b, color, field+'-'+r['case']))

    for panel, group in enumerate(traces):
        left = 34+728*panel
        page.extend([box(left, 581, 704, 341, PAPER),
                     text(left+24, 617, 'CD'[panel], 21, TEAL, weight=700),
                     text(left+60, 617, ('6 x 8', '4 x 12')[panel]+' array', 21, NAVY, weight=700),
                     text(left+680, 617, 'Gain over prior search (%)', 18, GRAY, 'end')])
        for v in (0, 3, 6, 9, 12):
            page.extend([line(left+56, 850-14*v, left+686, 850-14*v),
                         text(left+44, 855-14*v, str(v), 16, GRAY, 'end')])
        for k, r in enumerate(group):
            a = left+83+53*k
            gain = 100.*(float(r['matched_best'])/float(r['matched'])-1.)
            require(0. <= gain <= 13., 'clipped percentage')
            ink = TEAL if r['case'] == 'S007' else BLUE
            page.append(f'<rect id="gain-{r["case"]}" x="{a-13}" y="{850.-14.*gain:.6f}" '
                        f'width="26" height="{14.*gain:.6f}" fill="{ink}"/>')
            page.append(text(a, round(840-14*gain, 3), f'{gain:.2f}', 14, NAVY, 'middle', 700))
            page.append(text(a, 879, format((k+1)/100, '.2f'), 15, GRAY, 'middle'))
        page.append(text(left+365, 905, 'Protected-station limit / receiver noise', 16, GRAY, 'middle'))
    page.extend([text(42, 959, 'At limit 0.02 the 4 x 12 array gains 12.58%. Changing only user 3 and repricing'
                      ' achieves 3.05149, close to the joint result.', 18, NAVY, weight=700),
                 text(42, 995, 'Values combine the 60/84-candidate comparison with the new starts.'
                      '   Gains below 0.005% round to zero.   All 96 single-LEO settings are in signs.csv.', 16),
                 '</svg>', ''])
    return '\n'.join(page)


def check(svg, rows):
    root = ET.fromstring(svg)
    tags = [v for v in root if 'id' in v.attrib]
    by_id = {v.get('id'): v for v in tags}
    require(len(tags) == len(by_id) == 80, 'unique labels')
    seen = 0
    for row in rows:
        name = row['case']
        if name[0] != 'S':
            continue
        i = int(name[1:])
        if i >= 48 or i%4 < 2:
            continue
        seen += 1
        panel, j = i%2, i//4
        x = 117+728*panel+53*j
        for key in ('matched', 'matched_best'):
            circle = by_id[key+'-'+name]
            xy = by_id[f'trace-{panel}-{key}'].get('points').split()[j]
            a, b = map(float, xy.split(','))
            require(a == x == float(circle.get('cx')) and b == float(circle.get('cy')), 'trace')
            require(abs((494.-b)/27.-float(row[key])) < 2.e-7, 'minimum ordinate')
        bar = by_id['gain-'+name]
        expected = max(0., float(row['matched_change_pct']))
        require(float(bar.get('x'))+13 == x and
                abs(float(bar.get('height'))/14.-expected) < 4.e-8 and
                abs((850.-float(bar.get('y')))/14.-expected) < 4.e-8, 'gain')
    require(seen == 24, 'all selected settings')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tables', type=Path, default=HERE, help='directory with signs.csv')
    p.add_argument('--out', type=Path, help='new SVG file')
    a = p.parse_args()
    rows = read('signs.csv', a.tables)
    svg = figure(rows)
    f = a.out or HERE/'sign-gains.svg'
    if a.out:
        with f.open('x', encoding='utf8', newline='') as stream:
            stream.write(svg)
    actual = f.read_bytes().decode('utf8')
    check(actual, rows)
    require(actual == svg, 'figure content')
    print('48 SINRs and 24 percentage gains verified')


if __name__ == '__main__':
    main()
