"""Negative controls and alternative-form checks on the public numerical records."""
from copy import deepcopy
import json
import math
import unittest
from v1_summary import (HERE,read,load,findings,check_numbers,annotation_bounds,bound,
                         additional,mappings,checks,envelopes)
from coordinates import CLOSED,SINR


class Preprint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs=load()
        cls.result=read(HERE/'check.json')

    def test_recompute(self):
        q=findings(*self.inputs)
        check_numbers(q,self.result)
        self.assertEqual(len(q['rows']),212)
        self.assertEqual(sum(g['above']for g in q['summary'].values()),140)
        self.assertEqual(sum('closed'in r for r in q['rows']),108)
        self.assertEqual(len(self.inputs[4]),58)

    def test_shifts(self):
        singular=[r for r in self.result['rows']if r['bound']['shifts']==1]
        self.assertEqual([r['figure']for r in singular],[8,9])
        for r in singular:
            z=r['bound']
            self.assertEqual(z['targets'],4)
            self.assertGreater(r['reading'],z['interference_db'])
            self.assertAlmostEqual(z['interference_db'],10*math.log10(1/3))
            self.assertLess(z['combined_db'],min(z['interference_db'],z['power_db']))

    def test_axis_swap(self):
        a=deepcopy(self.inputs[4])
        a[-1]['Kphi'],a[-1]['Ktheta']=a[-1]['Ktheta'],a[-1]['Kphi']
        with self.assertRaises(ValueError):
            findings(*self.inputs[:4],a,self.inputs[5])

    def test_position(self):
        z=deepcopy(self.inputs[5])
        z['records'][0]['choices'][0]=100
        with self.assertRaises(ValueError):
            findings(*self.inputs[:5],z)

    def test_ordinates(self):
        refs=self.inputs[0]
        self.assertEqual(refs['annotations']['2']['gain'],CLOSED)
        self.assertEqual(refs['annotations']['2']['sinr'],SINR)
        self.assertEqual(len(envelopes(refs)),17)
        v=deepcopy(refs)
        v['figures']['11']['series'][-1]['x'][1]=2
        with self.assertRaises(ValueError):
            envelopes(v)

    def test_angular_limit(self):
        z=self.inputs[0]['annotations']
        for k,a in z.items():
            out=annotation_bounds(a)
            for i,row in enumerate(a['gain']):
                peak=400**4*10**(-7.388)
                signal=peak*10**(min(row[i]+.005,0)/5)
                interference=sum(peak*10**((x-.005)/5)for j,x in enumerate(row)if i!=j)
                self.assertAlmostEqual(10*math.log10(signal/(1+interference)),out[i]['coherent'])
                self.assertTrue(out[i]['above'])
                self.assertFalse(out[i]['above_interference'])


if __name__=='__main__':
    unittest.main()
