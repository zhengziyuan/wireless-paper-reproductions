"""Regression tests for the conditional rate ceilings and plot comparisons."""
from copy import deepcopy
import unittest
import numpy as np
from bound_summary import HERE,verify,verify_native,summarize,read,delta
from ceiling import fixed,protect
from phase_ceiling import upper


class UpperBounds(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=read(HERE/'bounds.json')
        cls.ref=read(HERE/'reference.json')

    def test_reference(self):
        s=verify()
        self.assertEqual([len(z) for z in s['figures'].values()].count(7),1)
        self.assertEqual(sum(m['outside']for t in s['figures'].values()for p in t for m in p['methods'].values()),40)
        self.assertEqual(sum(m['outside']for t in s['figure5'].values()for m in t),14)
        self.assertEqual(sum(t['count']for t in s['checks']),2279)
        self.assertFalse(delta(4,4.2,.25)['outside'])

    def test_missing_sweep(self):
        tables=deepcopy(self.data['tables'])
        tables['20'][1]['limits'].pop()
        with self.assertRaises(ValueError):
            summarize(20,self.ref,*tables['20'])

    def test_missing_native(self):
        d=deepcopy(self.data['matlab'])
        d['phase']['panels'][0]['count']-=1
        with self.assertRaises(ValueError):
            verify_native(self.data['tables'],d)

    def test_diagonal(self):
        g=np.eye(4)[None,:2,:].astype(complex)
        S,b,lo,v=protect(g)
        self.assertGreater(lo,0.)
        self.assertAlmostEqual(b[0]+sum(v[0]),100.00001)
        H=np.eye(4)[None,2:,:].astype(complex)
        y,p=fixed(H,S,b)
        self.assertAlmostEqual(float(y.sum()),2*np.log2(1+b[0]/2))
        np.testing.assert_allclose(p,b[0]/2,atol=1e-10)

    def test_aligned_phases(self):
        a=np.zeros((1,1,3,2),complex)
        a[0,0,:,0]=[1,1j,-1]
        u,_,_=upper(a,np.eye(2)[None],np.array([2.]))
        self.assertGreaterEqual(u[0],np.log2(1+2*9)-1e-12)
        self.assertAlmostEqual(u[0],np.log2(19),places=7)


if __name__=='__main__':
    unittest.main()
