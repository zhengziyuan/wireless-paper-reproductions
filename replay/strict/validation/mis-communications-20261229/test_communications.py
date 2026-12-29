"""Regression tests for the published scans, including negative cases."""
import copy
from pathlib import Path
import unittest
import numpy as np
from beams import HERE, read, positions, schedule, patterns, recompute, replay, simplex
from comparison import figure8
from geometry import enumerate_rows, summarize
from verify_communications import audit, compare


class Measurements(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.z = read(HERE / 'selected.json')
        cls.v = audit()
        cls.refs = read(HERE / 'figure8-readings.json')

    def test_population(self):
        compare(self.v, read(HERE / 'checks.json'), 1e-9)
        self.assertEqual(self.v['rows'],75452)
        self.assertEqual(self.v['same_state']['curve_values'],16606)
        self.assertEqual(self.v['groups']['8legacy-MIS']['passed'],5808)
        self.assertEqual(self.v['groups']['8legacy-MIS']['inner_caps'],335)
        self.assertEqual(self.v['groups']['8py-MIS']['passed'],6000)

    def test_mu_schedule(self):
        self.assertEqual(sum(len(schedule(i)) for i in range(1,6001)),115200)
        self.assertTrue(all(.001 <= schedule(i)[-1] < .002 for i in range(1,6)))
        with self.assertRaises(ValueError):
            schedule(0)

    def test_native_counts(self):
        for f in (7,8):
            for s in ('MIS','SMS'):
                q=self.v['groups'][str(f)+'mat-'+s]
                self.assertEqual(q['projected_passes'],115200)
                self.assertEqual(q['rowmean_passes'],0 if s=='MIS' else 115200)

    def test_full_window(self):
        self.assertEqual(positions([1,64],[1,36]).shape,(29,36))
        self.assertEqual(positions([1,64],[1,36])[-1].tolist(),list(range(28,64)))
        self.assertEqual(positions([8,8],[0,4]).shape,(1,0))
        with self.assertRaises(ValueError):
            positions([3,4],[4,3])

    def test_all_dimensions(self):
        all_rows=list(enumerate_rows())
        self.assertEqual(all_rows,read(HERE/'configurations.json'))
        self.assertEqual(summarize(all_rows),read(HERE/'dimensions.json'))
        self.assertEqual(sum(r['patterns'] for r in all_rows),17922)
        self.assertTrue(all(abs(r['dynamic_snr']-40.96)<1e-12 for r in all_rows if r['figure']==11))

    def test_no_reordering(self):
        v=figure8(self.z,self.refs)
        for source in ('fig','eps'):
            for lang in ('python','matlab'):
                self.assertEqual(v[source][lang]['labels_passing'],[5])
                self.assertGreater(self.v['fig8_sum_bound'][source][lang]['lower_bound'],.00316)

    def test_final_stop_only(self):
        state=self.z['11']['python']['MIS']
        self.assertEqual(state['start'],4869)
        self.assertTrue(replay(state)['projected_pass'])
        self.assertFalse(state['recorded_stops_pass'])
        self.assertEqual(self.v['groups']['11-index-0MIS']['final_pass_earlier_miss'],1079)

    def test_reject_bad_domain(self):
        z=copy.deepcopy(self.z['8']['python']['MIS'])
        z['X'][0][0]=.4
        with self.assertRaises(ValueError):
            recompute(z)
        z=copy.deepcopy(self.z['7']['python']['MIS'])
        z['phi'][1]=[0.,0.]
        with self.assertRaises(ValueError):
            patterns(z,[0])

    def test_rowwise_projection(self):
        z=np.array([[3.,-2.,1.],[3.,3.,0.]])
        np.testing.assert_allclose(simplex(z),np.array([[1.,0.,0.],[.5,.5,0.]]),atol=1e-15)
        self.assertFalse(replay(self.z['8']['matlab']['MIS'])['open_simplex'])

    def test_axis_symmetry(self):
        angles=[-65.,-30.,30.,65.]
        z=copy.deepcopy(self.z['7']['python']['MIS'])
        self.assertGreater(abs(patterns(z,angles)[0,0]-patterns(z,angles)[-1,0]),1e-3)
        z['ms1']=[2,1]
        p=patterns(z,angles)
        np.testing.assert_allclose(p,p[::-1],atol=1e-14)


if __name__=='__main__':
    unittest.main()
