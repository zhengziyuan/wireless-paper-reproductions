"""Check published Figure 13 without timing the solvers again."""
from copy import deepcopy
import csv
import io
from pathlib import Path
import unittest
import xml.etree.ElementTree as ET

from timing9 import products, read


def validate(root):
    """Check coverage, recompute the medians, compare the tables and both SVGs."""
    data = read(root/'clocks.json')
    bundle = products(data)
    for name, payload in bundle.items():
        if name != 'clocks.json' and (root/name).read_text(encoding='utf8') != payload:
            raise ValueError(f'inconsistent {name}')
    for name, start in [('figure-13.svg', 'One phase start'), ('three-starts.svg', 'Three phase starts')]:
        labels = ' '.join(ET.fromstring(bundle[name]).itertext())
        if not all(s in labels for s in [start, 'LEO 10 dB', 'RIS to user 9 dB', 'Logarithmic axis']):
            raise ValueError('chart labels')
    count = 0
    for r in csv.DictReader(io.StringIO(bundle['clock-summary.csv'])):
        block = data['batches'][r['control']]['layouts'][int(r['layout'])]
        groups = block['methods'][r['scheme']]['groups']
        if int(r['calls']) != sum(g['calls'] for g in groups):
            raise ValueError('call count')
        for axis in ['wall', 'cpu']:
            ms = sorted(g[axis+'_s']*1000/g['calls'] for g in groups)
            val = float(r[axis+'_median_ms'])
            if abs(val-ms[2]) > 1.e-11*val:
                raise ValueError('median')
        count += len(groups)
    if count != 360:
        raise ValueError('coverage')
    return count


class ClockTests(unittest.TestCase):
    root = Path(__file__).resolve().parent

    def test_saved_products(self):
        self.assertEqual(validate(self.root), 360)

    def test_reject_mismatch(self):
        src = read(self.root/'clocks.json')
        data = deepcopy(src)
        data['batches']['sphere_one']['layouts'][0]['settings']['ground_db'] = 10.
        with self.assertRaises(ValueError):
            products(data)
        data = deepcopy(src)
        cell = data['batches']['sphere_one']['layouts'][0]['methods']['AP-AO']
        cell['groups'][1]['cpu_s'] = .1
        with self.assertRaises(ValueError):
            products(data)


if __name__ == '__main__':
    unittest.main()
