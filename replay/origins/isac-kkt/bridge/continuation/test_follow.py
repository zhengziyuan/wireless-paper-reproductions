"""Local, synthetic and independent checks for the continuation method."""
from collections import Counter
import unittest

import numpy as np

from branch_checks import (Case, scene, regions, field, local, expand, overlap_gradient, retract,
                           permitted, envelope, normal, CUT, pack, branch)
from intervene import angles, crossings, level, TARGET, TICK, SMALL, choose
from decimal_check import utility
from bridge_model import HALF_TURN
from model import K0


class Checks(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(4218)
        a,b = rng.normal(size=(2,4,6))
        w = a+1j*b
        self.w = w/np.linalg.norm(w)
        self.p = np.exp(1j*rng.normal(size=36))
        self.r = np.array([.034,-.026,.15,.018,.041,-.11])
        self.rng = rng

    def channel(self,b,sign,mirror=False):
        x = scene(Case(b,'Rot+None' if sign=='off' else 'Rot+Rot',sign,mirror),[2])
        angles = self.r.copy()
        if not x.enabled:
            angles[3:] = 0.
            return x,(self.w,self.p,angles)
        u = np.array([[.3,.6,np.sqrt(.55)],[-.4,-.7,np.sqrt(.35)]])
        x.bs.u[0,-2:] = u[::-1]
        d = x.ris.offset[0,-2:].copy()
        x.ris.u[0,-2:] = u*HALF_TURN if mirror else u
        x.ris.offset[0,-2:] = x.ris.u[0,-2:,0]*10.
        if sign=='C':
            x.cross *= np.exp(-2j*K0*(x.ris.offset[0,-2:]-d))
        return x,(self.w,self.p,angles)

    def test_utility_derivative_and_target_energy(self):
        for b in (0,2):
            for sign in ('H','T','C','off'):
                x,s = self.channel(b,sign)
                z = local(x,0,*s)
                h = overlap_gradient(x,s)
                d = self.rng.normal(size=len(h))
                d /= np.linalg.norm(d)
                step = min(1.e-6,z['grazing']*.1)
                self.assertGreater(step,1.e-8)
                def values(a):
                    v = retract(x,*s,d*a,z['free'],unit=False,box=False)
                    q = x.evaluate(*expand(v))
                    g = [pack(q['gw'][0])]
                    if x.enabled:
                        g.append(q['angle'][0])
                    g.append(q['rotation'][0,z['free']])
                    return np.r_[q['utility'][0],q['overlap'][0],np.concatenate(g)]
                expected = np.r_[z['g']@d,h@d,z['h']@d]
                actual = (values(step)-values(-step))/(2.*step)
                np.testing.assert_allclose(expected,actual,atol=7.e-6,rtol=5.e-6)

    def test_decimal(self):
        for b in (0,2):
            for sign in ('H','T','C','off'):
                x,s = self.channel(b,sign)
                a,e = utility(x,s)
                c = x.diagnostics(*expand(s))
                self.assertAlmostEqual(float(a),c['utility'][0],10)
                self.assertAlmostEqual(float(e),c['overlap'][0],9)

    def test_triangle(self):
        x,s = self.channel(2,'T',True)
        p = field(x,0,s[1],s[2])[0]
        f = x.field(x.channels(s[2][None]),s[1][None])[0]
        np.testing.assert_allclose(p,f,atol=2.e-10)
        state = choose(x,s,[(float(utility(x,s)[0]),'same',s)],Counter())
        self.assertEqual(state[0],'hold')

    def test_no_surface(self):
        for b in (0,2):
            x,s = self.channel(b,'off')
            z = local(x,0,*s)
            probe = branch(x,expand(s))
            self.assertEqual(regions(x,x.channels(s[2][None])).shape,(1,70))
            self.assertEqual(z['h'].shape,(51,51))
            # Inert rays and passive commands cannot alter the direct field.
            x.cross[:] = 1.e6-1.e6j
            x.bs.u[0,-2:] = np.array([[.4,0.,np.sqrt(.84)],[0.,-.7,np.sqrt(.51)]])
            x.ris.u[0] *= -1
            y = local(x,0,self.w,-self.p,s[2])
            for k in ('g','h','value','overlap'):
                np.testing.assert_allclose(z[k],y[k],atol=1.e-12)
            self.assertEqual(probe['visible'][0],0)

    def test_weak_direction(self):
        x,s = self.channel(2,'off')
        w,p,r = s
        r[:] = 0.
        w[:] = 0.
        w[:,:4] = .5*np.eye(4)
        indices = 4+np.flatnonzero(x.desired)
        x.bs.u[0,indices] = [np.sqrt(1.-1.e-14),0.,1.e-7]
        self.assertTrue(permitted(x,s))
        a = local(x,0,*s)['overlap']
        self.assertGreater(a,TARGET)
        self.assertLess(a,1.e-10)
        hp = overlap_gradient(x,s)
        result = list(level(x,s,hp,Counter()))
        self.assertTrue(result)
        for point in result:
            value = x.diagnostics(*expand(point))['overlap'][0]
            self.assertTrue(permitted(x,point))
            self.assertLess(abs(value/TARGET-1),1.e-5)
        for flag in (False,True):
            diag,vec = envelope(x,s,flag)
            self.assertTrue(np.isfinite(vec).all() and diag['linear']>=0.)

    def test_grazing_and_clipping(self):
        x,s = self.channel(0,'H')
        a = s[2]
        a[:3] = [np.pi/2-1.e-10,0.,0.]
        U = np.array([[0.,0.,1.]])
        roots = crossings(U,a[:3],0)
        self.assertTrue(len(roots)>0)
        self.assertAlmostEqual(roots[0],np.pi/2,11)
        poses = list(angles(x,a))
        self.assertTrue(any(label=='face' and v[0]==np.pi/2 for label,v in poses))
        self.assertTrue(all(np.max(abs(v)-x.limits)<=0. for _,v in poses))
        self.assertTrue(any(abs(v[1]-SMALL)<1.e-13 for _,v in poses))
        self.assertTrue(any(abs(v[1]+TICK)<1.e-13 for _,v in poses))


if __name__=='__main__':
    unittest.main()
