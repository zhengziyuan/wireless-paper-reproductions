"""Synthetic and draw-based checks of both bridge orientations."""
import unittest
import numpy as np

from bridge_model import (Case, CASES, DRAWS, Outward, scene, closest, turn_pose)
from field_replay import (arrays, bank, score, discrepancy, field_floor, WANTED, CARRIER,
                          reflected)
from solve_bridge import local, order, newton, search


class Bridge(unittest.TestCase):
    def setUp(self):
        self.ids = (1,2,3,4,5,6,7,8)
        rng = np.random.default_rng(19677)
        W = rng.normal(size=(2,len(self.ids),4,6))
        W = W[0]+1j*W[1]
        self.w = W/np.linalg.norm(W,axis=(1,2))[:,None,None]
        self.p = np.exp(1j*rng.normal(size=(len(self.ids),36)))
        self.r = rng.uniform(-.37,.37,size=(len(self.ids),6))
        self.raw = bank(self.ids)

    def test_inputs(self):
        self.assertEqual(len(set(CASES)),36)
        self.assertEqual(len(DRAWS),100)
        self.assertEqual(int(sum(WANTED)),2)
        for i,c in enumerate(CASES):
            self.assertEqual(i,c.number)
            self.assertEqual(c.point.k,2)
            self.assertEqual(c.point.power,1.)
            self.assertEqual(c.point.rho,10)

    def test_steering(self):
        for c in CASES:
            x = scene(c,self.ids)
            pose = np.clip(self.r,-x.limits,x.limits)
            a = arrays(self.raw,pose,c.b,c.mirror)
            use = c.sign
            F = a.field(use,self.p)
            t = score(self.w,F)
            expected = x.evaluate(self.w,self.p,pose)
            np.testing.assert_allclose(F,expected['field'],atol=2.e-11,rtol=1.e-10)
            for k in ('nmse','rate','utility','overlap'):
                np.testing.assert_allclose(t[k],expected[k],atol=1.e-10,rtol=1.e-10)

    def test_visibility(self):
        u = self.raw.copy()
        # Positive azimuth/elevation inputs are known, with the second
        # bridge path grazing the surface plane exactly.
        u[:,49:57] = [.5,.7,.2,.9,.2,.8,.85,.5]
        for b in (0,2):
            a = arrays(u,np.zeros_like(self.r),b)
            self.assertTrue(a.visible()[:,0].all())
            self.assertFalse(a.visible()[:,1].any())
            self.assertTrue(np.all(a.parts('T')[:,:,1]==0))
            self.assertTrue(np.all(a.parts('H')[:,:,1]==0))

    def test_single_path(self):
        for b in (0,2):
            a = arrays(self.raw,self.r,b)
            for k in (0,1):
                left = a.parts('H')[:,:,k,:]
                for target in ('T','C'):
                    right = a.parts(target)[:,:,k,:]
                    q = closest(left,right,self.p)
                    np.testing.assert_allclose(abs(q),1.,atol=1.e-14)
                    self.assertLess(float(max(discrepancy(left,right,self.p,q))),1.e-12)
                    delta = ((left*self.p[:,None,:]-right*q[:,None,:])@a.g)
                    self.assertLess(float(abs(delta).max()),1.e-11)

    def test_mirror(self):
        for b in (0,2):
            a = arrays(self.raw,self.r,b)
            t = arrays(self.raw,turn_pose(self.r),b,True)
            np.testing.assert_allclose(a.bridge('H'),t.bridge('T'),atol=2.e-12)
            np.testing.assert_array_equal(a.visible(),t.visible())
            np.testing.assert_allclose(turn_pose(turn_pose(self.r)),self.r,atol=0.)
            z = self.r.copy()
            z[:,3:] = 0
            a = arrays(self.raw,z,b)
            t = arrays(self.raw,z,b,True)
            np.testing.assert_allclose(a.field('H',self.p),t.field('T',self.p),atol=1.e-11)
        # At a tilt, changing just the path azimuths can move a bridge ray
        # from the visible to the invisible side.
        x = self.raw.copy()
        x[:,49:57] = [.5,.7,.5,.61,.5,.7,.5,.61]
        pose = np.zeros_like(self.r)
        pose[:,4] = 1.
        ref = arrays(x,pose,0)
        other = arrays(x,pose,0,True)
        self.assertTrue(ref.visible().all())
        self.assertFalse(other.visible().any())

    def test_fit_and_floor(self):
        rng = np.random.default_rng(7023)
        shape = (4,36)
        C = rng.normal(size=(4,*shape))
        left,right = C[0]+1j*C[1],C[2]+1j*C[3]
        p = self.p[0]
        q = closest(left[None],right[None],p[None])[0]
        truth = (abs(left)**2+abs(right)**2).sum()-2.*abs((right.conj()*left).sum(0)).sum()
        self.assertAlmostEqual(np.linalg.norm(left*p-right*q)**2,truth,10)
        g = np.eye(36)
        f,s = field_floor(left,right,g,p)
        self.assertTrue(0.<f<np.sqrt(truth)<2*s)
        small,_ = field_floor(left,left,g,p)
        self.assertLess(small,1.e-10)
        # Column-wise lower bound must still hold with linearly dependent columns.
        w = np.ones((36,2))
        a,_ = field_floor(left,right,w,p)
        self.assertLessEqual(a,np.linalg.norm((left*p-right*q)@w)+1.e-10)

    def test_differentials(self):
        rng = np.random.default_rng(89112)
        for b in (0,2):
            for sign in ('H','T','C'):
                c = Case(b,'Rot+Rot',sign)
                x = scene(c,[1])
                # Force two visible, distinct bridge directions. Both
                # surfaces and all digital streams can move in this check.
                u = np.array([[.4,.3,np.sqrt(.75)],[-.6,.2,np.sqrt(.6)]])
                old = x.ris.offset[0,-2:].copy()
                x.bs.u[0,-2:] = u[::-1]
                x.ris.u[0,-2:] = u
                x.ris.offset[0,-2:] = 10.*u[:,0]
                if sign=='C':
                    x.cross *= np.exp(-2j*CARRIER*(x.ris.offset[0,-2:]-old))
                v = self.w[0],self.p[0],self.r[0]
                a = local(x,0,*v)
                state = [q[None] for q in v]
                y = x.evaluate(*state)
                first = np.r_[order.encode(y['gw'][0]),y['angle'][0],y['rotation'][0]]
                self.assertAlmostEqual(y['utility'][0],a['value'],10)
                np.testing.assert_allclose(first,a['g'],atol=2.e-9,rtol=2.e-9)
                d = rng.normal(size=len(first))
                d /= np.linalg.norm(d)
                step = min(2.e-6,a['grazing']/10)
                self.assertGreater(step,1.e-8)
                def at(h):
                    z = order.retract(x,*v,h*d,a['free'],unit=False,box=False)
                    return local(x,0,*z)
                hi,lo = at(step),at(-step)
                grad = (hi['value']-lo['value'])/(2.*step)
                jac = (hi['g']-lo['g'])/(2.*step)
                np.testing.assert_allclose(d@first,grad,atol=3.e-7,rtol=2.e-6)
                np.testing.assert_allclose(a['h']@d,jac,atol=3.e-6,rtol=3.e-6)
                self.assertEqual(isinstance(x.ris,Outward),sign in ('C','T'))

    def test_shared_solver_untouched(self):
        self.assertIsNot(order.local,local)
        self.assertIsNot(search,newton.search)
        self.assertIs(newton.search.__globals__['local'],order.local)
        x = scene(CASES[0],[1])
        state = self.w[0],self.p[0],self.r[0]
        y,z = order.local(x,0,*state),local(x,0,*state)
        for key in ('g','h','value'):
            np.testing.assert_array_equal(y[key],z[key])


if __name__=='__main__':
    unittest.main()
