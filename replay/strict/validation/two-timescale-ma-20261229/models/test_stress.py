"""Paired geometry errors, unprojected constraints and receiver checks."""
import json
import sys
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from stress import BASE, cases, summarize, replay, nominal, offsets, mechanical, match, population
from physics import generated


class Position(unittest.TestCase):
    def test_summary(self):
        x=summarize(BASE.parent,{n:cases(n) for n in (4,6)},json.loads((BASE/'vectors.json').read_bytes()))
        match(x,json.loads((BASE/'stress.json').read_bytes()))
        self.assertEqual(x['earlier_indices'],list(range(0,51,5)))
        self.assertEqual(sum(r['draws_per_language'] for r in x['arrays']),20400000)
        self.assertFalse(x['paper_pass'])

    def test_true_receiver(self):
        for n in (4,6):
            for g in (0,41,98):
                self.assertLess(replay(n,g,(0,1,2,25,50)),1e-8)

    def test_generator(self):
        for n in (4,6):
            a=offsets(n,3)
            for level in (0,4,10,21,50):
                *_,rng=generated(n,n-1,3)
                self.assertTrue(np.array_equal(a[level],rng.uniform(-level/1000,level/1000,(n,2))))
            x,_=nominal(BASE.parent,n,3)
            a[3,0,0]=.004
            with self.assertRaisesRegex(ValueError,'amplitude'):
                mechanical(x,a)

    def test_unpaired(self):
        data=cases(4)
        data[0]['means'][15][1][1]+=.05
        with self.assertRaisesRegex(ValueError,'mean gap'):
            population(BASE.parent,4,data)
        with self.assertRaisesRegex(ValueError,'numeric value'):
            match({'delta':[.02]}, {'delta':[.03]})

    def test_paired_draws(self):
        from displacement import MODES
        from physics import mobile,channel,scenario
        records=json.loads((BASE/'motion-gaps.json').read_bytes())['rows']
        expected={(n,t['g'],m) for n in (4,6) for t in cases(n)
                  for j,m in enumerate(MODES) if t['cross'][j]>1.e-6}
        self.assertEqual(len(expected),len(records))
        for t in records:
            n,g,m=t['N'],t['g'],t['mode']
            expected.remove((n,g,m))
            self.assertEqual(t['count'],sum(len(q['indices'])for q in t['levels']))
            self.assertEqual([r['k']for r in t['levels']],list(range(51)))
            self.assertLess(t['same_location'],1e-8)
            sc=scenario(n,n-1,g,100.)
            x,_=nominal(BASE.parent,n,g)
            np.testing.assert_array_equal(x[:,MODES.index(m)],t['positions'][:2])
            disp=offsets(n,g)
            for k,row in enumerate(t['levels']):
                r=np.asarray([mobile(channel(y+disp[k],sc),1.,m)[0]for y in x[:,MODES.index(m)]])
                d=abs(r[0]-r[1])
                self.assertAlmostEqual(row['maximum'],d.max(),delta=1e-8)
                self.assertTrue(set(np.nonzero(d>1.01e-6)[0])<=set(row['indices'])<=set(np.nonzero(d>.99e-6)[0]))

    def test_no_projection(self):
        # Deliberately reduce a nominal half-wavelength separation.
        t=np.array([[0.,0.],[.5,0.],[0.,1.],[.5,1.]])
        u=np.zeros((51,4,2));u[50,0,0]=.05
        x,a,b=mechanical(np.tile(t,(2,2,1,1)),u)
        self.assertAlmostEqual(x[-1,0,0,0,0],.05)
        self.assertAlmostEqual(a[-1,0,0],-.05)
        self.assertGreater(b.min(),0)


if __name__=='__main__':
    unittest.main()
