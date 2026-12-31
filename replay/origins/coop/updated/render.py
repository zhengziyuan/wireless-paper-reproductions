"""Generate the simulation panels in a new run or verify the released tables."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
from xml.etree import ElementTree as ET

from clean_model import HERE, need
from clean_table import read, curves, table
from panels import draw


def artifacts(root):
    data, measurements, report = curves(root)
    plots = draw(data, measurements)
    need(len(plots) == 12 and len(data) == 1360, 'figure and table coverage')
    for text in plots.values():
        validate_plot(text)
    return dict(curves=table(data), summary=table(measurements), audit=report, plots=plots)


def validate_plot(text):
    doc = ET.fromstring(text)
    ns = '{http://www.w3.org/2000/svg}'
    need(doc.tag == ns+'svg' and doc.find(ns+'title') is not None and doc.find(ns+'desc') is not None,
         'accessible chart')
    need(len(list(doc.iter(ns+'text'))) >= 25 and 'href=' not in text and '<image' not in text,
         'standalone vector panel')
    def visit(tag, dx, dy):
        # Markers use coordinates local to their enclosing translation.
        shift = tag.get('transform')
        if shift:
            need(shift.startswith('translate(') and shift.endswith(')'), 'SVG transform')
            a, b = shift[10:-1].split(',')
            dx, dy = dx+float(a), dy+float(b)
        for attr in ('x', 'x1', 'x2', 'y', 'y1', 'y2'):
            if attr in tag.attrib:
                shift, limit = (dx, 1440) if attr[0] == 'x' else (dy, 940)
                need(0 <= float(tag.get(attr))+shift <= limit, 'visible coordinates')
        for pair in tag.get('points', '').split():
            x, y = map(float, pair.split(','))
            need(0 <= x+dx <= 1440 and 0 <= y+dy <= 940, 'visible vertices')
        for child in tag:
            visit(child, dx, dy)

    visit(doc, 0., 0.)


def compare_csv(ref, current):
    def rows(s):
        return list(csv.reader(io.StringIO(s)))
    a, b = rows(ref), rows(current)
    need(a[0] == b[0] and len(a) == len(b), 'table shape')
    for r, t in zip(a[1:], b[1:]):
        need(len(r) == len(t), 'table width')
        for x, y in zip(r, t):
            if x != y:
                need(math.isclose(float(x), float(y), rel_tol=1.e-11, abs_tol=1.e-11), 'table recomputation')


def compare_report(a, b):
    if isinstance(a, dict):
        need(set(a) == set(b), 'report keys')
        for k in a:
            compare_report(a[k], b[k])
    elif isinstance(a, float):
        need(math.isclose(a, b, rel_tol=1.e-9, abs_tol=1.e-8), 'numerical summary')
    else:
        need(a == b, 'audit count or label')


def verify(root=HERE):
    product = artifacts(root)
    compare_csv((root/'curves.csv').read_text('utf-8'), product['curves'])
    compare_csv((root/'clock-summary.csv').read_text('utf-8'), product['summary'])
    compare_report(read(root/'audit.json'), product['audit'])
    for name, content in product['plots'].items():
        need(content == (root/name).read_text('utf-8'), f'recomputed panel {name}')
    return product['audit']


def write(root):
    out = artifacts(root)
    files = {'curves.csv': out['curves'], 'clock-summary.csv': out['summary'],
             'audit.json': json.dumps(out['audit'], ensure_ascii=False, allow_nan=False, indent=1)+'\n',
             **out['plots']}
    need(not any((root/name).exists() for name in files), 'choose a new run with no rendered output')
    for name, text in files.items():
        with (root/name).open('x', encoding='utf8', newline='\n') as f:
            f.write(text)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--new', type=Path, help='folder containing newly generated states and clocks')
    root = parser.parse_args().new
    if root is not None:
        write(root)
    print(json.dumps(verify(root or HERE), indent=2, allow_nan=False))
