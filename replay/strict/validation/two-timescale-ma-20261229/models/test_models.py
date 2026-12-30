"""Reconcile the retained trajectory evidence and test invalid substitutions."""
from copy import deepcopy
import unittest
import numpy as np
from model_curves import HERE,read,pages,compare,curves,SCHEMES
from trajectory_example import data_for,verify
from model_plots import chart
from rayleigh import spatial,series,moments
from physics import scenario,fixed_positions,channel,mobile


class Scattering(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.charts=read(HERE/'vectors.json')
        cls.figures=[i for i in (14,16)if (HERE/f'pair{i}/summary.json').is_file()]
        assert 16 in cls.figures

    def test_recorded(self):
        for f in self.figures:
            summary=compare(f)
            for name,items in summary['decisions'].items():
                self.assertEqual(set(items),{'MRT','ZF'})
                for z in items.values():
                    self.assertEqual(z['geometries'],300)
                    self.assertEqual(z['evaluations'],z['states']*2000)
            for mode in SCHEMES:
                expected=chart(pages(f),self.charts,mode)
                self.assertEqual(expected,(HERE/f'pair{f}'/(mode.lower()+'.svg')).read_text('utf8'))

    def test_bad_records(self):
        q=pages(16)[0]
        changed=deepcopy(q)
        changed['rows'][0]['equivalence']['ZF_corr']=1.e-3
        with self.assertRaises(AssertionError):curves(changed,self.charts)
        changed=deepcopy(q)
        changed['rows'][1]['motion'][1]['MRT']['first_stop']=False
        with self.assertRaises(AssertionError):curves(changed,self.charts)
        changed=deepcopy(q)
        changed['average']['python']['ZF_iid']['mean'][0]+=.01
        with self.assertRaises(AssertionError):curves(changed,self.charts)
        changed=deepcopy(q)
        changed['average']['matlab']['ZF_corr']['observed'][2]=0
        with self.assertRaises(AssertionError):curves(changed,self.charts)
        changed=deepcopy(q)
        changed['average']['python']['MRT_corr']['comparison'].reverse()
        with self.assertRaises(AssertionError):curves(changed,self.charts)

    def test_examples(self):
        for f in self.figures:
            for d in (5,10,15):
                job,u,sc=data_for(f,d)
                records=read(HERE/f'pair{f}'/f'checks-{d}.json')
                row=records[job['realization']]
                self.assertEqual(row['index'],u['index'])
                for j in range(2):
                    for mode in SCHEMES:
                        self.assertEqual(len(u['models'][j][mode]),row['motion'][j][mode]['sweeps']+1)
                if d==5:
                    for j in range(2):
                        self.assertLess(max(verify(u['models'][j],sc,u['rates'][j]).values()),1.e-8)

    def test_receiver(self):
        for n in (6,8):
            sc=scenario(n,5,7,10.)
            x=fixed_positions(n)
            cov,R,eig=spatial(x)
            self.assertGreater(eig.min(),0)
            np.testing.assert_allclose(R@R,cov,atol=1.e-13,rtol=0)
            for mode in SCHEMES:
                calc,_=series(x[None,:,:],sc,mode)
                for j,root in enumerate((None,R)):
                    y=mobile(channel(x,sc,root),1.,mode)[0]
                    self.assertAlmostEqual(calc[0,j],float(y.mean()),10)

    def test_moment_formula(self):
        # For one uncorrelated scalar channel with mean sqrt(k*c) and
        # scattered variance c, E|h|^4 = (k^2+4k+2)*c^2.
        k=3.;g=4.;v=g/(1+k)
        sc=np.zeros((1,2)),np.array([g]),k,None
        rate=moments(np.zeros((1,2)),sc)
        self.assertAlmostEqual(float(rate),np.log2(1+(k*k+4*k+2)*v*v/g),12)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    unittest.main()
