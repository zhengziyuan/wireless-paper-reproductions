"""Mutation tests and independent distribution checks on the largest 20 dB point."""
import copy
import math
import unittest
import numpy as np

from comparison import summarize,read_point
from verify_grid import HERE,read,verify_record,inputs,fixed_designs,paired


class GridTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = HERE/'case-18'
        cls.f = read(cls.folder/'inputs.json')
        cls.x,cls.ph,cls.P,_ = inputs(cls.f)
        cls.bank = read(cls.folder/'python.json')['records']
        cls.samples = read(cls.folder/'python-samples.json')

    def check(self,row):
        verify_record(self.x,self.P,self.ph,row,'python')

    def test_complete_largest_set(self):
        self.assertEqual(21,len(self.bank))
        selected = fixed_designs(self.bank,6)
        self.assertEqual({s:r['start_id'] for s,r in selected.items()},
                         {s:r['selected_id'] for s,r in self.samples.items()})

    def test_missing_nonwinner(self):
        with self.assertRaises(ValueError):
            fixed_designs(self.bank[:-1],6)

    def test_wrong_snr_requirement(self):
        with self.assertRaises(ValueError):
            inputs(dict(self.f,nhu_db=-3))

    def test_legacy_ground_factor(self):
        with self.assertRaises(ValueError):
            inputs(dict(self.f,ground_db=20))

    def test_invented_phase_stop(self):
        r = copy.deepcopy(self.bank[-1])
        r['stops'][-2]['residual'] += 1e-5
        with self.assertRaises(ValueError):
            self.check(r)

    def test_failed_slot_promoted(self):
        r = copy.deepcopy(self.bank[0])
        r['failure'] = 'diagnostic'
        with self.assertRaises(ValueError):
            self.check(r)

    def test_qt_gate(self):
        r = copy.deepcopy(self.bank[0])
        r['diagnostics']['reported_primal'] = 1e-3
        with self.assertRaises(ValueError):
            self.check(r)

    def test_early_stop(self):
        r = copy.deepcopy(self.bank[-1])
        r['stops'][-1]['it'] -= 1
        with self.assertRaises(ValueError):
            self.check(r)

    def test_wrong_design(self):
        r = copy.deepcopy(self.bank[-1])
        r['state']['no_ris'] = True
        with self.assertRaises(ValueError):
            self.check(r)

    def test_permuted_samples(self):
        d = copy.deepcopy(self.samples)
        x = d['AO']['samples']
        x[2],x[7] = x[7],x[2]
        self.assertNotEqual(x[2],x[7])
        with self.assertRaises(ValueError):
            paired(self.x,fixed_designs(self.bank,6),d)

    def test_paired_differences(self):
        d,rows = summarize(20)
        self.assertEqual(d['scalar_rates'],36000)
        self.assertEqual(len({(row['U'],row['scheme']) for row in rows}),18)
        for row in rows:
            self.assertAlmostEqual(row['paired_matlab_minus_python'],row['matlab_sample_mean']-row['python_sample_mean'],11)
            self.assertLessEqual(row['paired_se'],row['python_se']+row['matlab_se']+1e-11)
            self.assertTrue(math.isfinite(row['reading']))
        self.assertIs(d['paper_pass'],False)

    def test_common_channels(self):
        _,d,_ = read_point(18)
        x = np.asarray(d['python']['AO']['samples'])
        y = np.asarray(d['matlab']['AO']['samples'])
        self.assertGreater(np.corrcoef(x,y)[0,1],.99)


if __name__=='__main__':
    unittest.main()
