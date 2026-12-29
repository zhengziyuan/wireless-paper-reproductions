"""Negative controls for the stored sensing audit."""
import copy
import json
import unittest
import numpy as np
import census
from census import HERE,require
import subgates
import measure
import profiles


def read(name):
    return json.loads((HERE/name).read_text('utf8'))


class SensingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {l:census.load(l) for l in census.LANGUAGES}
        cls.states = read('selections.json')['states']
        cls.status = read('subgates.json')

    def test_selected_starts(self):
        result = census.verify()
        self.assertEqual([result[l]['reconstructed_selection']['start'] for l in census.LANGUAGES],[851,3072])
        self.assertEqual(result['matlab']['cap_and_pass_ids'],[5455])
        self.assertEqual(read('classes.json'),subgates.run())
        self.assertEqual(read('source-counts.json')['matlab_first_segment_failed_ids'],
                         [r[0] for r in self.rows['matlab'][:2155] if not r[1]])

    def test_gap_in_population(self):
        with self.assertRaises(ValueError):
            census.classify(self.rows['python'][1:])
        with self.assertRaises(ValueError):
            subgates.classify(self.rows['matlab'],self.status['matlab'][:-1])

    def test_kkt_threshold_strictness(self):
        row = self.rows['python'][850].copy()
        row[6] = row[9]
        self.assertEqual(census.check(row)[0],'combined_pass')
        row[4] = row[5]
        with self.assertRaises(ValueError):
            census.check(row)

    def test_do_not_elevate_3072(self):
        row = self.rows['matlab'][3071]
        self.assertEqual(census.check(row)[0],'cap_with_final_kkt')
        z = copy.deepcopy(self.states['3072'])
        z['all_inner'] = True
        with self.assertRaises(ValueError):
            measure.verify_state(z,row)

    def test_cap_does_not_imply_failure(self):
        z = copy.deepcopy(self.states['5455'])
        self.assertTrue(z['all_inner'])
        self.assertEqual(z['history'][0]['reason'],'iteration_cap')
        self.assertLess(z['history'][0]['norm'],z['history'][0]['tolerance'])
        self.assertIn(5455,[r[0] for r in self.status['matlab']])
        z['history'][0]['stored_entries'] = 3999
        with self.assertRaises(ValueError):
            measure.verify_state(z,self.rows['matlab'][5454])

    def test_schedule_change(self):
        z = copy.deepcopy(self.states['851'])
        z['metrics']['binary_schedule'][0] = [0]*25
        with self.assertRaises(ValueError):
            measure.evaluate(z)

    def test_phase_change(self):
        z = copy.deepcopy(self.states['851'])
        for key in ('real','imag'):
            z['state']['phi'][key][6] *= -1
        with self.assertRaises(ValueError):
            measure.evaluate(z)

    def test_dual_perturbation(self):
        z = copy.deepcopy(self.states['3072'])
        z['metrics']['multipliers'][1] += 0.01
        with self.assertRaises(ValueError):
            measure.verify_state(z,self.rows['matlab'][3071])

    def test_binary_and_kkt_differ(self):
        row = self.rows['matlab'][4735]
        self.assertEqual((row[1],row[12]),(0,1))
        self.assertGreater(row[13]-row[15],row[9])
        data = copy.deepcopy(self.status['matlab'])
        next(s for s in data if s[0]==4736)[3] = 1
        with self.assertRaises(ValueError):
            subgates.classify(self.rows['matlab'],data)

    def test_means_require_all_starts(self):
        means = read('averages.json')['data']
        means['matlab']['n'][0] = 5280
        with self.assertRaises(ValueError):
            profiles.traces(means)

    def test_native_comparison(self):
        native = read('matlab.json')
        python = read('fields.json')
        self.assertEqual(native['compared'],2*9*91*361*2)
        self.assertIs(native['paper_pass'],False)
        for k,z in self.states.items():
            record = native['x'+k]
            info = measure.verify_state(z,self.rows[z['language']][int(k)-1])
            for a,b in [('stationarity','stationarity'),('min_binary','min_binary_metric'),
                        ('complementarity','complementarity'),('maximum_constraint','maximum_constraint')]:
                self.assertLess(abs(record[a]-info[b]),2e-10)
            self.assertEqual(record['placements'],info['placements_one_based'])
            self.assertEqual(record['caps'],len(info['cap_steps']))
            self.assertEqual(record['inner_misses'],len(info['missed_inner_tests']))
            if k=='5455':
                continue
            self.assertLess(max(record['max_gain_difference'],record['max_sinr_difference']),1e-9)
            self.assertLess(max(python['legacy_same_state_maximum_absolute'][k].values()),1e-9)

    def test_linear_grid_anchors(self):
        for key in ['851','3072']:
            z = self.states[key]
            gain,sinr = measure.patterns(z,measure.evaluate(z))
            self.assertEqual(gain.shape,(9,91,361))
            np.testing.assert_allclose(gain[:,:,0],gain[:,:,-1],rtol=0,atol=1e-12)
            np.testing.assert_allclose(gain.max((1,2)),1,rtol=0,atol=1e-12)
            np.testing.assert_allclose(np.ptp(sinr[:,0,:],axis=1),0,rtol=0,atol=1e-12)


if __name__=='__main__':
    unittest.main()
