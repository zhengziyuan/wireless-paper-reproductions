"""Regenerate all analytical bounds, native comparisons and finite controls."""
import copy
import unittest
from population_report import *
from plot_evidence import chart
from validation import scalar_checks


class Population(unittest.TestCase):
    def test_moments(self):
        items=read(HERE/'supports.json')['rows']
        actual=calculate(read(ROOT/'configuration.json'))
        self.assertEqual(len(actual),36)
        for row,old in zip(actual,items,strict=True):
            for label in ('panel','U','db','elements'):self.assertEqual(row[label],old[label])
            for kind in NAMES:
                for test,v in POLICY.items():
                    now=row[kind][test]
                    q=old[kind][test]
                    # Near-equal certificates can exchange rank on other math libraries.
                    self.assertAlmostEqual(now['bound'],q['bound'],places=7)
                    value=(q['offset']+q['mean']+v*q['sd'])/LN2
                    self.assertAlmostEqual(value,q['bound'],places=11)
                    self.assertGreaterEqual(min(q['supports']),5.)
                    self.assertGreater(min(q['slope']),0.)
                    self.assertGreater(q['mu'],0.)

    def test_cubature(self):
        tests=scalar_checks()
        old=read(HERE/'supports.json')['tests']
        for key in ('support_checks','price_checks'):self.assertEqual(tests[key],old[key])
        for t,z in zip(tests['quadrature'],old['quadrature'],strict=True):
            self.assertEqual(t['channel_nodes'],59049)
            self.assertLess(t['moment_error'],1.e-11)
            for key in ('triangle_margin','mean_slack','sd_slack'):
                self.assertAlmostEqual(t[key],z[key],places=9)

    def test_thresholds(self):
        q=regenerate()
        self.assertEqual(chart(q),(HERE/'comparison.svg').read_text('utf8'))
        for x in q['rows']:
            a=x['above']
            self.assertFalse(a['simultaneous_95'] and not a['individual_99'])
            self.assertFalse(a['individual_99'] and not a['expectation'])
        # A mismatched rate from one language must be detected.
        trial=copy.deepcopy(read(HERE/'native.json'))
        trial['values'][0][4]+=.001
        with self.assertRaises(ValueError):
            compare(read(HERE/'supports.json'),trial,read(ROOT/'axes/results.json'),read(ROOT/'bounds.json'))


if __name__=='__main__':unittest.main()
