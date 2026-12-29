"""Recover the two-layer solution and retain every conditional exception."""
from analytic import *
import comparison
import unittest
from copy import deepcopy


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s=read(HERE/'settings.json')['points']
        cls.r=verify()

    def test_source(self):
        comparison.verify()
        self.assertAlmostEqual(cap(10,30),6.12)
        self.assertAlmostEqual(cap(10,30,-43.88)-cap(10,30),30.)
        self.assertEqual(len(self.r['bound']),24)

    def test_choices(self):
        solutions=[(s,r['units'][0]) for s,r in zip(self.s,self.r['jobs'],strict=True) if r['defined']]
        self.assertEqual(sum(len(v['ties']) for _,v in solutions),88)
        for s,v in solutions:
            for k,value in enumerate(schedule(s)):
                if k not in v['ties']:
                    self.assertEqual(value,v['choices'][k])
        w=deepcopy(solutions[0][1]['choices'])
        for wrong in (-1,0,25,True,1.5):
            w[0]=wrong
            with self.assertRaises(ValueError):
                nearest(self.s[0],w)

    def test_singular(self):
        for p in self.s:
            if p['ms1']==p['ms2']:
                for fn in (rates,schedule,positions):
                    with self.assertRaises(ValueError):
                        fn(p)

    def test_rejections(self):
        z=read(HERE/'figure15.json')
        for key,value in [('x',[12,15,18,21,24,27]),('label','RIS'),('y',[1,2])]:
            d=deepcopy(z)
            d['points'][0][key]=value
            with self.assertRaises(ValueError):
                against_readings(d)
        for a in (float('nan'),float('inf'),2.,[1.]):
            with self.assertRaises(ValueError):
                close(1.,a)


if __name__=='__main__':
    unittest.main()
