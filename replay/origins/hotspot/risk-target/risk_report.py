"""Separate printed comparisons from numerical checks. Never used in optimization."""
from pathlib import Path
import csv
import io
import json
import math
import argparse

HERE = Path(__file__).resolve().parent
FAMILY = ('Individual', 'Frame')


def read(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def reconcile(rows, native):
    counts = native['old_test_and_max_in_frame_order']
    assert len(rows) == len(counts) == 108
    out = io.StringIO(newline='')
    write = csv.writer(out, lineterminator='\n').writerow
    write(['scene', 'db', 'U', 'method', 'rule', 'printed', 'raw', 'inversion', 'count',
           'printed_over', 'raw_over', 'inversion_over', 'count_over', 'band', 'separated'])
    network = {(r['db'], r['U'], r['method'], r['policy']): r for r in read(HERE.parent/'network.csv')}
    stats = {}
    for rule in FAMILY:
        stats[rule] = [0] * 5
    for frame, (counter, maximum) in zip(rows, counts, strict=True):
        rule = frame['rule']
        name = 'reliability' if rule == 'Individual' else 'frame-risk'
        old = json.loads((HERE.parent/name/('design-%02d.json' % int(frame['scene']))).read_bytes())
        values = [f for i in old['slots'] for f in old['trials'][i]['attempts'][frame['method']]['miss']]
        raw = max(values) if rule == 'Individual' else math.fsum(values)
        key = (frame['db'], frame['U'], frame['method'], rule)
        cell = network[key]['max_individual' if rule == 'Individual' else 'any_union_bound']
        assert format(raw, '.11g') == cell
        inverse = float(frame['old_test'])
        band = 2e-11 * (1 if rule == 'Individual' else len(values))
        probs = (raw, inverse, counter)
        assert abs(maximum-float(frame['old_max'])) < 2e-11
        assert abs(raw-inverse) < band and abs(counter-inverse) < band and max(probs) < .1
        flags = [int(x > .0999) for x in (float(cell), *probs)]
        flags += [int(min(probs) > .0999 + band)]
        write([frame['scene'], *key, cell, *[format(x, '.17g') for x in probs], *flags[:4], band, flags[4]])
        stats[rule] = [a+b for a, b in zip(stats[rule], flags, strict=True)]
    return out.getvalue(), stats


def chart(rows):
    ink = '#17384c'
    colors = {'NoRIS':'#637689', 'TwoStage':'#b44f29', 'AO':'#007968'}
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="810" viewBox="0 0 1160 810">',
           '<title>Hotspot rate gained when raising the assigned risk budget from 9.99% to 10%</title>',
           '<rect width="1160" height="810" fill="#fbfcfd"/>',
           '<g font-family="Arial,sans-serif">']
    def label(x, y, text, size=14, color=ink, anchor='start', weight=400):
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}">{text}</text>')
    def line(x1,y1,x2,y2,col='#ced9df',width=1):
        out.append(f'<line x1="{x1}" y1="{y1:.3f}" x2="{x2}" y2="{y2:.3f}" stroke="{col}" stroke-width="{width}"/>')
    def mark(x,y,j,col):
        if j == 0:
            out.append(f'<rect x="{x-4}" y="{y-4:.3f}" width="8" height="8" fill="{col}"/>')
        elif j == 1:
            out.append(f'<path d="M{x},{y-6:.3f} l5,10 h-10 Z" fill="{col}"/>')
        else:
            out.append(f'<circle cx="{x}" cy="{y:.3f}" r="4.5" fill="{col}"/>')
    label(38,44,'Moving the risk budget from 9.99% to 10%',28,weight=700)
    label(38,73,'Paired gain in frame-average hotspot rate   /   bit/s/Hz   /   logarithmic scale',17)
    for j,(method,color) in enumerate(colors.items()):
        mark(767+128*j,49,j,color)
        label(781+128*j,55,('Direct','Two-stage','AO')[j],16,color,weight=700)
    for i, rule in enumerate(FAMILY):
        top = 157+300*i
        label(39,top-48,('A   Individual risk, per protected link','B   Frame risk, equal shares across all protected links')[i],18,weight=700)
        for m, d in enumerate((0,10,20)):
            x = 100+369*m
            label(x+135,top-13,f'{d} dB satellite factor',15,anchor='middle')
            def Y(value):
                assert 10**-4.5 < value <= .1
                return top + 54 * (-math.log10(value)-1)
            for z in (.1,.01,.001,.0001):
                y = Y(z)
                label(x-8,y+5,f'{z:g}',13,anchor='end')
                line(x,y,x+277,y)
            for u in range(1,7):
                x1 = x+10+51*(u-1)
                label(x1,top+211,u,14,anchor='middle')
                for j,(method,color) in enumerate(colors.items()):
                    r, = [q for q in rows if q['method']==method and q['rule']==rule
                          and int(q['U'])==u and int(q['db'])==d]
                    value = float(r['limit_minus_goal'])
                    x2 = x1+10*(j-1)
                    e = 1.96*float(r['limit_minus_goal_se'])
                    low, high = Y(value-e), Y(value+e)
                    line(x2,low,x2,high,color,1.6)
                    line(x2-2,low,x2+2,low,color)
                    line(x2-2,high,x2+2,high,color)
                    mark(x2,Y(value),j,color)
    label(580,713,'Number of hotspot users',16,anchor='middle',weight=700)
    line(38,731,1120,731)
    label(38,757,'Each pair keeps its own original slot assignment, phase and beam directions. Only the transmit powers change.',15)
    label(38,782,'Markers show feasible endpoints on 1,000 common draws. Whiskers show ±1.96 paired SE. Optimization brackets are in frames.csv.',15)
    out.append('</g></svg>')
    return '\n'.join(out)+'\n'


def files():
    frames = read(HERE/'frames.csv')
    native = json.loads((HERE/'native.json').read_bytes())
    labels, summary = reconcile(frames, native)
    return {'resolution.csv':labels, 'sensitivity.svg':chart(frames)}, summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, help='new output directory')
    args = parser.parse_args()
    products, stats = files()
    if args.out:
        args.out.mkdir(exist_ok=False, parents=True)
    for name, text in products.items():
        if args.out:
            (args.out/name).write_bytes(text.encode())
        else:
            assert (HERE/name).read_bytes() == text.encode(), name
    print('Counts above goal: printed, stored, Python, MATLAB, above diagnostic band', stats)
