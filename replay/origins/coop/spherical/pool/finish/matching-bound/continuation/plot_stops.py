"""Small SVG of every start. Data inputs are starts.csv and statistics.json."""
import math
from html import escape


def svg(starts, stat):
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="680" viewBox="0 0 1120 680">',
           '<title>Matched MR-TTS phase search | all 360 returned controls</title>',
           '<desc>Each circle represents one sign initialization. The horizontal axis shows the '
           'initial budget gradient and the vertical axis the extended-budget gradient. '
           'Controls meeting the test lie on the identity line without an extra run.</desc>',
           '<rect width="1120" height="680" fill="#ffffff"/>',
           '<g font-family="Arial,Helvetica,sans-serif" fill="#17354b">']

    def text(x, y, s, size=15, weight=400, align='start', color='#17354b'):
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{align}" '
                   f'font-weight="{weight}" fill="{color}">{escape(str(s))}</text>')

    def line(x1, y1, x2, y2, color='#d6e0e7', pattern='none'):
        out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" '
                   f'stroke="{color}" stroke-dasharray="{pattern}"/>')

    values = [float(r[k]) for r in starts for k in ('returned_grad', 'post_grad')]
    low = min(-10, math.floor(math.log10(max(min(values), 1.e-16))))
    high = max(-7, math.ceil(math.log10(max(values))))
    scale = 425 / (high - low)
    start, bottom = 103, 550
    x0 = lambda v: start + scale * (math.log10(max(10.**low, v)) - low)
    y0 = lambda v: bottom - scale * (math.log10(max(10.**low, v)) - low)
    text(45, 44, 'When does another phase search matter?', 29, 700)
    text(45, 74, 'MR-TTS   /   24 three-satellite and 96 single-satellite settings   /   3 starts each',
         17, color='#425c70')
    text(101, 109, 'After continuation', 15, 600)
    for i in range(low, high + 1):
        x, y = x0(10.**i), y0(10.**i)
        line(start, y, start+425, y)
        line(x, bottom-425, x, bottom)
        text(x, bottom+24, f'1e{i}', 13, 400, 'middle')
        text(start-11, y+5, f'1e{i}', 13, 400, 'end')
    line(start, bottom, start+425, bottom-425, '#61778b')
    gate = 5.e-8
    line(x0(gate), bottom-425, x0(gate), bottom, '#773150', '5 4')
    line(start, y0(gate), start+425, y0(gate), '#773150', '5 4')
    text(315, 605, 'At the first return', 15, 600, 'middle')
    colors = {0: '#007d82', 1: '#bd500b'}
    for r in sorted(starts, key=lambda x: int(x['status'])):
        status = int(r['status'])
        x, y = x0(float(r['returned_grad'])), y0(float(r['post_grad']))
        label = f"{r['id']} mask {r['mask']} | status {status}"
        out.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="3.5" '
                   f'fill="{colors.get(status, "#5c42a8")}" fill-opacity=".72">'
                   f'<title>{escape(label)}</title></circle>')
    text(594, 135, 'First return code', 21, 700)
    for pos, label in [(792, 'starts'), (906, 'pass'), (1030, 'pass after')]:
        text(pos, 177, label, 14, 600, 'end')
    for i, z in enumerate(stat['status']):
        status = z['status']
        label = {0: '0   success', 1: '1   budget'}.get(status, f'{status}   other')
        y = 214 + 34*i
        text(594, y, label, 17, 600, color=colors.get(status, '#5c42a8'))
        for pos, key in [(792, 'n'), (906, 'passed'), (1030, 'after_passed')]:
            text(pos, y, z[key], 17, 600, 'end')
    line(594, 316, 1030, 316)
    text(594, 352, 'Power-reserved service', 21, 700)
    text(594, 385, 'Largest gain in minimum linear SINR', 16)
    for i, (group, label) in enumerate([('multi', 'Three satellites'), ('single', 'Single satellite')]):
        text(594, 424+34*i, label, 16)
        text(1030, 424+34*i, format(stat[group]['max_reserved_gain'], '.4g'), 18, 600, 'end')
    text(594, 492, 'Best of the three starts, including retained trials.', 15)
    text(594, 523, 'A sign search can still miss the global maximum.', 15)
    text(594, 564, 'Dashed lines mark the 5e-8 gradient threshold.', 15, color='#773150')
    text(594, 592, 'Both axes use max absolute derivative per radian.', 15)
    text(45, 650, 'Controls passing at the first return stay on the diagonal. Overlap is expected.',
         15, color='#425c70')
    return '\n'.join(out+['</g>', '</svg>', ''])
