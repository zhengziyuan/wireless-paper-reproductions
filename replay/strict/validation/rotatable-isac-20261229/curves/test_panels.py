"""Positive and negative checks for derived chart and fixed-array evidence."""
from copy import deepcopy
import unittest
import numpy as np
from paper_axes import need
from relationships import HERE,read,report,replay,checked
from panels import charts
from limits import replay as verify_limits, limit_table, same, compare
from banks import joined,raw,direct,free_space


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan=read(HERE.parents[3]/'coverage/isac-plan.json')
        cls.src=read(HERE/'readings.json')
        cls.entries=read(HERE/'arrays.json')['entries']
        cls.limits=read(HERE/'witnesses.json')
        cls.native=read(HERE/'matlab.json')

    def test_readings(self):
        q=replay()
        same(q,read(HERE/'relationships.json'))
        self.assertEqual(len(q['objective']),186)
        self.assertEqual([t['misses']for t in q['totals']],[0,0,0,0,16])
        self.assertEqual(len(q['intersections']),14)
        self.assertEqual(sum(max(map(abs,z['difference']))>.001 for z in q['intersections']),3)
        m=self.native['identity']
        self.assertEqual(m['misses'],[t['misses']for t in q['totals']])
        self.assertLess(m['peak'],1e-11)
        for k,name in enumerate(['vertices','unsupported','dominated']):
            self.assertEqual(m[['counts','unsupported','dominated'][k]],[r[name]for r in q['tradeoff'].values()])

    def test_limits(self):
        q=verify_limits()
        self.assertEqual(len(q['fixed']),21)
        self.assertEqual(q['below_minimum'],18)
        self.assertEqual(len(q['masked']),54)
        failures=[v for v in q['masked'] if v['shortfall']>0]
        self.assertEqual([(v['first'],v['x'],v['tag']) for v in failures],[(8,7,'Fix+Rot')])
        self.assertTrue(all(v['ris_fixed_min']<v['nmse'] for v in q['fixed']))
        self.assertEqual(q['above_rate'],0)
        self.assertEqual(q['above_utility'],0)
        t=self.native['geometry']
        self.assertEqual(t['rate_count'],2000)
        self.assertLess(t['max_rate_error'],1.e-9)
        for row,a in zip(t['intervals'],self.limits,strict=True):
            self.assertLess(max(abs(row[j]-a[k])for j,k in enumerate(['lower','upper'])),1e-10)
            self.assertGreater(min(row[2:]),0)

    def test_charts(self):
        for k,v in charts(self.src,replay(),read(HERE/'limits.json')).items():
            self.assertEqual((HERE/(k+'.svg')).read_text('utf-8'),v)

    def test_water(self):
        h=np.eye(2,dtype=complex)
        self.assertAlmostEqual(free_space(h,1.),2*np.log2(501),10)
        self.assertEqual(free_space(np.zeros_like(h),1.),0.)
        h[:,0]=0.
        self.assertAlmostEqual(free_space(h,1.),np.log2(1001),10)
        self.assertEqual(direct(raw(3,(1,4),0),1,4,0).shape,(4,3))
    def test_fail_closed(self):
        changed=deepcopy(self.limits)
        changed[0]['dual']=[0.]*66
        with self.assertRaises(ValueError):limit_table(changed)
        changed=deepcopy(self.limits)
        changed[1]['primal_real'][0][0]=-1
        with self.assertRaises(ValueError):limit_table(changed)
        q=deepcopy(self.src)
        q['figures']['11']['order'].reverse()
        with self.assertRaises(ValueError):checked(q)
        q=deepcopy(self.entries)
        q[0]['activation'][3][0]=3
        with self.assertRaises(ValueError):joined(q,self.plan)
        q=deepcopy(self.plan)
        q[4]['original_case_settings'][0]['rotation_legend']['swept_array']='RIS'
        with self.assertRaises(ValueError):compare(self.src,q,self.entries,self.limits)


if __name__=='__main__':
    unittest.main()
