"""Regression checks for the data-independent cooperative study."""
import math
import unittest

from pathlib import Path
from unittest.mock import patch

from clean_model import HERE, Wide, banks, check_one, codes, designs, solve_one
from clean_table import read, curves
from clean_timing import verify as check_clocks
from render import verify


class RevisedStudy(unittest.TestCase):
    def test_grid(self):
        self.assertEqual(len(codes()), 216)
        for group, _, cfg in codes():
            self.assertTrue(cfg.signed)
            self.assertEqual(cfg.counts[0]*cfg.counts[2], 48)
            if group == 'single':
                self.assertEqual(150, cfg.power)
                self.assertEqual(cfg.antenna_shape, (4, 12) if isinstance(cfg, Wide) else (6, 8))
        for g, x, cfg in designs():
            if g in (2, 3):
                self.assertAlmostEqual(10*math.log10(cfg.power), x, places=11)

    def test_fresh_case(self):
        # One physical solve with Python file and NumPy data reads disabled.
        # Checking the inputs and the certificate needs no target score.
        _, index, cfg = codes()[0]
        error = AssertionError('A fresh simulation attempted to access a data file')
        with patch.object(Path, 'open', side_effect=error), patch('builtins.open', side_effect=error), \
                patch('numpy.load', side_effect=error):
            fresh = solve_one(cfg, index)
        self.assertEqual(len(fresh['methods']), 8)
        self.assertTrue(all(r['certified'] for r in fresh['methods'].values()))

    def test_reports(self):
        q = verify()
        self.assertEqual(q['simulation_rows'], 1360)
        self.assertEqual(q['clock_groups'], 120)
        for z in q['groups'].values():
            self.assertLess(z['largest_dense_error'], 1.e-6)
            self.assertLess(z['largest_relative_gap'], 2.e-7)

    def test_rates(self):
        data, _, _ = curves(HERE)
        source = {(d['case'], d['scheme']): d for d in data if d['figure'] == 11}
        for row in data:
            if row['figure'] == 12:
                same = source[row['case'], row['scheme']]
                total = sum(math.log2(1+same['sinr_'+str(k)]) for k in range(1, 7))
                self.assertAlmostEqual(total, row['value'], places=11)
                self.assertEqual(same['minimum'], row['minimum'])

    def test_tamper(self):
        first = read(sorted((HERE/'states').glob('multi-*.json'))[0])[0]
        cfg = next(iter(banks()['multi']))
        first['methods']['AP-AO']['gt'] += .1
        with self.assertRaises(ValueError):
            check_one(first, cfg)
        clocks = read(HERE/'clocks.json')
        clocks['layouts'][0]['methods']['AP-AO']['groups'][0]['cpu_s'] = 0.
        with self.assertRaises(ValueError):
            check_clocks(clocks)

    def test_matlab(self):
        q = read(HERE/'native.json')
        for label, count, methods in (('multi', 120, 960), ('single', 96, 192)):
            row = q[label]
            self.assertEqual((row['points'], row['methods']), (count, methods))
            self.assertFalse(row['has_shared'])
            self.assertLess(max(row['standalone']), 5.e-4)


if __name__ == '__main__':
    unittest.main()
