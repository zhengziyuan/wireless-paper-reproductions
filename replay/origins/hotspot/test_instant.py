"""Short regression tests for the recovered and physical instantaneous models."""
import unittest
import numpy as np
from channel import config,link,combine,scatter
from transfer import parameters,archive_axis,describe,grid
from instant_solver import (limits,operating_point,base_power,evaluate,downlink,
                            simplex,scale,residuals,run)
from screen import settings,validate
from joint import transform,gradient,joint
from phase_design import two_eval,penalty,passive
from trust_phase import derivatives,move
from alternating import alternate


class Conventions(unittest.TestCase):
    def test_layout_numbers(self):
        expected=[19,13,14,15,16,17,18]
        self.assertEqual([r['layout'] for r in archive_axis()],expected)
        self.assertEqual([r['elements'] for r in archive_axis()],list(range(600,4201,600)))
        self.assertEqual(len(set(settings())),38)
        self.assertEqual(len(set(grid())),48)
        self.assertEqual(config('4a',6)['beta'],15.)
        self.assertEqual(config('4b',6)['beta'],99.)
        self.assertEqual(config('8b',7)['beta'],128.)
        self.assertEqual(config('7',20)['beta'],100.)

    def test_slicing(self):
        a,b,c,t=link(config('4a',4),7,19)
        # A receiver's position or gain may change. The independent
        # scattering array and the initial angles are still shared.
        for x,y in zip((a,b,c,t),link(config('4a',4),0,19),strict=True):
            np.testing.assert_allclose(x,y[7:],atol=1.e-13,rtol=1.e-13)
        small=link(config('9',4),7,19)[-1]
        np.testing.assert_array_equal(t[:,:20],small)
        self.assertGreater(np.max(abs(scatter(6,25,0,2,1)-scatter(6,25,0,2,2))),.2)

    def test_scope(self):
        with self.assertRaises(ValueError):
            with limits(100.,10**.3):
                with limits(27.,1.):self.assertEqual(operating_point(),(27.,1.))
                self.assertEqual(operating_point(),(100.,10**.3))
                with limits(-1.,1.):self.fail()
        self.assertEqual(operating_point(),(25.,2.))

    def test_reused_endpoints(self):
        for a,b in [(parameters('9',7),parameters('8a',4)),(parameters('scale',7),config('4a',6))]:
            for x,y in zip(link(a,0,3),link(b,0,3),strict=True):
                np.testing.assert_array_equal(x,y)
        a,b=describe(parameters('4a',6)),describe(config('4a',6))
        self.assertEqual(a['power_gain_per_hz'],b['power_gain_per_hz'])
        self.assertNotEqual(a['amplitude'],b['amplitude'])
        self.assertAlmostEqual(a['amplitude'],.28)
        self.assertAlmostEqual(b['amplitude'],.2)


class PowerAndAngles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h,cls.g,cls.r,cls.t=link(config('4b',5),0,3)
        cls.b=base_power(cls.h,11)
        cls.share=np.tile([.1,.1,.4,.25,.15],(3,1))
        cls.ch=combine(cls.h,cls.g,cls.r,cls.t)
        cls.result=evaluate(cls.h,cls.g,cls.r,cls.t,cls.share,cls.b)
        rng=np.random.default_rng(1720)
        cls.turn=rng.normal(size=cls.t.shape)
        cls.delta=rng.normal(size=cls.share.shape)
        cls.delta-=cls.delta.mean(axis=1,keepdims=True)

    def test_known_orthogonal_solution(self):
        # Unit channels remove interference exactly. With 15 protected
        # beams, the sole hotspot receives the entire remaining budget.
        h=np.eye(16,dtype=complex)[None]
        w=np.zeros((1,1,16),complex)
        r=np.zeros((1,1,1),complex)
        with limits(35.,2.):
            p=base_power(h,15)
            z=run(h,w,r,np.zeros((1,1)),p,'Direct',iterations=2)
            self.assertAlmostEqual(z['rates'][0,0],np.log2(6.),places=11)
            self.assertAlmostEqual(z['power'][0],35.)
            self.assertAlmostEqual(abs(z['W'][0,-1,-1])**2,5.)
            self.assertTrue(z['stopped'][0])
        ids,r=validate(h,p,15)
        self.assertEqual(ids.size,0)
        self.assertGreater(r['least_excluded_lower'],29.99)
        self.assertEqual(r['excluded'],[0])

    def test_lift(self):
        W,rates,margin,power=downlink(self.ch,self.result,11)
        for i,y in enumerate(self.ch@W):
            p=np.abs(y)**2
            s=p.diagonal().copy()
            np.fill_diagonal(p,0.)
            sinr=s/(1+p.sum(axis=1))
            np.testing.assert_allclose(sinr[:11],2.,atol=1.e-8)
            np.testing.assert_allclose(np.log2(1.+sinr[11:]),rates[i],atol=1.e-8)
            self.assertLess(abs(sum(rates[i])-self.result['rate'][i]),1.e-8)
            self.assertAlmostEqual(power[i],25.,places=7)

    def test_reduced_derivatives(self):
        def cost(a,w):
            return evaluate(self.h,self.g,self.r,self.t+a*self.turn,
                            self.share+w*self.delta,self.b)['rate']
        h=2.e-6
        for x,p,df in [('gs',self.delta,(cost(0,h)-cost(0,-h))/(2*h)),
                       ('gp',self.turn,(cost(h,0)-cost(-h,0))/(2*h))]:
            np.testing.assert_allclose(df,np.sum(self.result[x]*p,axis=1),rtol=2.e-5,atol=2.e-5)

    def test_fixed_w_derivative(self):
        W=downlink(self.ch,self.result,11)[0]
        e=2.e-6
        def val(z):return passive(self.h,self.g,self.r,self.t+z*self.turn,W)
        a,g=val(0)
        np.testing.assert_allclose(a,self.result['rate'],atol=1.e-8)
        np.testing.assert_allclose((val(e)[0]-val(-e)[0])/(2*e),(g*self.turn).sum(axis=1),atol=2.e-6)

    def test_bfgs_coordinates(self):
        z=np.column_stack((np.sqrt(self.share)*np.array([1.,-1.,1.,1.,-1.]),self.t))
        v=np.column_stack((self.delta,self.turn))
        e=1.e-6
        def cost(y):
            s,t=transform(y,5)
            return evaluate(self.h,self.g,self.r,t,s,self.b)['rate']
        g=gradient(z,self.share,self.result)
        np.testing.assert_allclose((cost(z+e*v)-cost(z-e*v))/(2*e),np.sum(v*g,axis=1),rtol=2.e-5,atol=3.e-5)

    def test_zero_shares(self):
        a=simplex(np.tile([2.,.1,-1.,-1.,-2.],(3,1)))
        y=evaluate(self.h,self.g,self.r,self.t,a,self.b)
        gap,_=residuals(y,a,True)
        W=downlink(self.ch,y,11)[0]
        np.testing.assert_array_equal(a[:,1:],0.)
        np.testing.assert_allclose(W[:,:,12:],0.,atol=1.e-8)
        np.testing.assert_allclose(gap,y['gs'].max(axis=1)-y['gs'][:,0],atol=1.e-12)

    def test_trust_hessian(self):
        P=penalty(self.h,11)
        y,g,H=derivatives(self.ch[:,11:],self.g,self.r*np.exp(1j*self.t[:,None,:]),P)
        def cost(dt):return two_eval(self.h,self.g,self.r,self.t+dt*self.turn,P)
        e=2.e-6
        a,d,r=cost(0)
        np.testing.assert_allclose(a,y,atol=1.e-8)
        np.testing.assert_allclose(g,d,atol=1.e-9)
        np.testing.assert_allclose(H,H.transpose(0,2,1),atol=1.e-12)
        np.testing.assert_allclose((cost(e)[1]-cost(-e)[1])/(2*e),
                                   (H@self.turn[:,:,None])[:,:,0],atol=2.e-4,rtol=5.e-6)
        np.testing.assert_allclose((cost(e)[0]-cost(-e)[0])/(2*e),
                                   (g*self.turn).sum(axis=1),atol=2.e-4,rtol=5.e-6)

    def test_trust_hard_case(self):
        v=np.array([[0.,.25],[.45,.8]])
        H=np.array([np.diag([1.,-1.]),np.diag([-1.,-2.])])
        d,g,t=move(v,H,np.ones(2))
        self.assertAlmostEqual(np.linalg.norm(d[0]),1.)
        self.assertAlmostEqual(d[0,1],.125)
        self.assertGreater(g[0],.51)
        np.testing.assert_allclose(d[1],[.45,.4],atol=1.e-8)

    def test_pairing(self):
        z=alternate(self.h,self.g,self.r,self.t,self.b,cap=20)
        j=joint(self.h,self.g,self.r,self.t,self.b,iterations=20)
        np.testing.assert_allclose(z['path'][:,0],j['path'][:,0],atol=1.e-8)
        for a in [z,j]:
            self.assertGreaterEqual(np.min(np.diff(a['path'],axis=1)),-1.e-9)
            self.assertLess(np.max(abs(a['power']-25.)),1.e-7)
            self.assertGreater(a['margin'].min(),-1.e-8)
        np.testing.assert_allclose(z['at20'].sum(axis=1),z['path'][:,20],atol=1.e-7)


if __name__=='__main__':unittest.main()
