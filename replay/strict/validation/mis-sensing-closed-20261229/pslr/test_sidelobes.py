"""Check complete starting banks and one fresh full-size grid calculation."""
from pathlib import Path
import sys
import unittest
import numpy as np
from schedule import HERE,load,verify,read
from sidelobes import Lattice,compute,state,MUS,measures

class TestPSLR(unittest.TestCase):
    def test_offline(self):
        t=verify()
        self.assertEqual(t['optimized_starts_claimed'],0)
        self.assertEqual(t['placement_scores_per_language'],18900000)
        self.assertFalse(t['full_figure_pass'])

    def test_ray(self):
        L=Lattice()
        for i in (0,850,3071,5999):
            expected=read(HERE/f'py-{200*(i//200):04d}.json')[i%200]
            np.testing.assert_allclose(compute(L,i),expected,atol=1e-9,rtol=0.)

    def test_limits(self):
        self.assertEqual(MUS[-1],10/8192)
        self.assertTrue(MUS[-1]>=.001>MUS[-1]/2)
        for i in (-1,6000):
            with self.assertRaises(ValueError):state(i)

    def test_smoothing(self):
        L=Lattice()
        z,_=state(0)
        gamma,exact=L.metrics(z)
        power=10**(-73.88/10)*abs(L.fields(z))**4
        for k in (0,4,8):
            ratios=power[k]/(power[L.masks[k]]+1e-12)
            for j in (0,7,13):
                test=-MUS[j]*np.logaddexp.reduce(-ratios/MUS[j],axis=0)
                np.testing.assert_allclose(test,gamma[j,k],rtol=1e-11,atol=1e-10)
        scores=measures(z,gamma,exact)
        for j in range(14):
            best=gamma[j].argmax(1)
            value=gamma[j,np.arange(9),best].min()
            self.assertAlmostEqual(scores[28+j],value,places=10)


if __name__=='__main__':
    unittest.main()

