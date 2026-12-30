"""Independent tests of the seven-settings report and specialized beam update."""
import sys
from pathlib import Path
import unittest
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent),str(HERE.parents[1]/'hotspot-instantaneous-20261229')]
from results import recompute,expand,read,SCHEMES,load_bank,match
from beam_equations import initialize,solve,Equations,observe
from rebuild import scene,decode,evaluate


class TestAperture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=recompute()

    def test_all_rows(self):
        for l,n in [('py',5721),('mt',7000)]:
            r=self.data[l]
            self.assertEqual(r['completed'],7000)
            self.assertEqual(r['new_rows'],n)
            self.assertEqual(len(r['series']),7)
            self.assertEqual(len({row['curves']['NoRIS']['mean'] for row in r['series']}),1)
            self.assertTrue(all(len(row['curves'])==len(SCHEMES) for row in r['series']))
            self.assertEqual(r['passed']+sum(len(row['nonpasses'])for row in r['series']),7000)
        self.assertEqual(self.data['py']['matches'],0)
        self.assertFalse(self.data['full_paper_pass'])

    def test_numerical_controls(self):
        cfg=read(HERE.parent/'setup.json')
        t=read(HERE/'reference-check.json')['rows']
        u=read(HERE/'initial-check.json')['rows']
        self.assertEqual(len(t),16)
        self.assertEqual(len(u),4)
        self.assertLess(max(abs(v['gap'])for v in u),1.e-5)
        self.assertLess(max(abs(v['difference'])for v in t),1.e-7)
        records=read(HERE.parent/'recovery.json')['records']
        for r in records:
            i=r['index']
            f,_=scene(cfg,r['prior'])
            old=read(HERE.parent/f'baselines-{i}.json')
            h=f['direct']+np.einsum('ijk,j->ik',f['cascade'],f['phi0'])
            C=np.vstack([h,f['nhu']])
            targets=np.r_[np.full(6,.001),f['nhu_target']]
            initial,report=initialize(C,targets,1.,100.)
            self.assertLess(report['absolute'],1.e-8)
            np.testing.assert_allclose(evaluate(f,f['phi0'],initial)[0],targets,rtol=0.,atol=1.e-8)
            self.assertLess(abs(np.linalg.norm(initial)**2-np.linalg.norm(decode(old['W0']))**2),1.e-5)
            signal,off,inter,sinr=observe(h@initial)
            a=signal/inter
            eq=Equations(C*10,a,targets[6:])
            z=eq.start(initial/10)
            _,J=eq.calculate(z)
            d=np.cos(np.arange(len(z))+.5)
            diff=(eq.calculate(z+d*1e-5)[0]-eq.calculate(z-d*1e-5)[0])/(2e-5)
            self.assertLess(np.max(abs(diff-J@d)),1.e-6)
            w,proof,_=solve(h,f['nhu'],initial,1.,100.,targets[6:],a)
            self.assertLess(max(proof['absolute'],proof['primal']),1.e-8)
            self.assertAlmostEqual(evaluate(f,f['phi0'],w)[1],proof['true_rate'],places=8)


    def test_paired_failures(self):
        from paired import relationship
        x=[(1.,0.,3.),(2.,2.,2.),(4.,4.,4.)]
        y=[(1.5,1.5,1.5),(1.,1.,1.),(4.,4.,4.)]
        m=relationship(x,y)
        self.assertEqual((m['wins'],m['ties'],m['losses']),(1,1,1))
        self.assertEqual((m['affected'],m['certain_wins'],m['certain_losses']),(1,1,0))
        self.assertAlmostEqual(m['lower'],-.5/3)
        self.assertAlmostEqual(m['upper'],2.5/3)
        with self.assertRaises(ValueError):
            relationship(x,y[:2])

    def test_negative(self):
        r=load_bank('mt',4000)[0]
        r[5][2]=1e-4
        with self.assertRaisesRegex(ValueError,'terminal errors'):
            expand(r,'mt')
        r=load_bank('py',8000)[0]
        r[2][1][1]+=0.2
        with self.assertRaisesRegex(ValueError,'sum of HU'):
            expand(r,'py')
        with self.assertRaises(ValueError):
            match({'foo':[1.]},{'foo':[1.0002]})


if __name__=='__main__':
    unittest.main()

