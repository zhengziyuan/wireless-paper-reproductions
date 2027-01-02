"""Coordinate, power, differentiability and schedule tests on small arrays."""
import itertools
import math
import unittest
import numpy as np
from aperture import rays,steering,shifts,pack,unpack,squared,read,HERE
from communication import Downlink,optimize
from maximin import dual
from sensing import Echo,DECLARED,RECOVERED,chirp,analytic_schedule,random_starts,envelope
from sense_grid import check_corr
from comm_grid import controls


def scene():
    return dict(ms1=[4,4],ms2=[3,3],Kphi=2,Ktheta=2,power_dbm=30)


class Geometry(unittest.TestCase):
    def test_samples(self):
        model=Downlink((4,6),(2,3),7)
        self.assertEqual(model.offsets,12)
        self.assertEqual(model.idx[0].tolist(),[0,1,2,6,7,8])
        self.assertEqual(model.idx[-1].tolist(),[15,16,17,21,22,23])
        self.assertEqual(shifts((3,4),(3,4)).shape,(1,12))
        with self.assertRaises(ValueError):shifts((2,2),(2,3))

    def test_axes(self):
        for columns in (False,True):
            x,y=(5,2)if columns else (2,5)
            r=steering((4,7),rays([30.],45.),.5,columns).reshape((4,7))[2,5]
            a=math.pi/math.sqrt(2.)*(math.sqrt(3.)*.5*x+.5*y)
            self.assertLess(abs(r-np.exp(1j*a)),1.e-12)

    def test_one_axis_endpoints(self):
        c=Downlink([1,64],[1,36],2)
        r=Downlink([1,64],[1,36],2,False)
        self.assertLess(np.linalg.norm(c.A[1]-c.A[0]),1.e-12)
        self.assertGreater(np.linalg.norm(r.A[1]-r.A[0]),1.)
        p=unpack(pack(c.A[0].conj()))
        h=c.response(p,np.ones(c.n))
        np.testing.assert_allclose(.01*squared(h),40.96,atol=1.e-11)

    def test_transpose(self):
        a=Downlink([4,7],[2,5],5,False)
        b=Downlink([7,4],[5,2],5)
        rng=np.random.default_rng(11)
        p,t=a.angles(rng.normal(size=a.size))
        def trans(q,shape):return q.reshape(shape).T.ravel()
        v=a.response(p,t)
        y=b.response(trans(p,a.first),trans(t,a.second))
        np.testing.assert_allclose(v.reshape(5,3,3).swapaxes(1,2),y.reshape(5,3,3),atol=1.e-12)

    def test_constant_second_surface(self):
        m=Downlink([4,5],[3,2],5)
        u=Downlink([4,5],[0,0],5)
        x=np.linspace(-1.,1.,m.m)
        y=m.fields(*m.angles(np.r_[x,np.zeros(m.n)]))
        np.testing.assert_allclose(y,np.repeat(u.fields(*u.angles(x)),m.offsets,axis=1),atol=1.e-12)
        z=dict(first=[4,4],second=[3,3],K=8,figure=10,SMS_elements=25)
        self.assertEqual(controls(z),('4x4-3x3-8','4x4-0x0-8','5x5-0x0-8'))

    def test_exact_schedule(self):
        for m in [Downlink([3,3],[2,2],3),Echo(scene())]:
            x=np.random.default_rng(17).normal(size=m.size)
            f,idx=m.choose(x)
            t=m.payout(m.response(*m.angles(x)))
            values=[min(t[m.target,list(u)])for u in itertools.product(range(m.offsets),repeat=m.k)]
            self.assertAlmostEqual(min(f),max(values),places=10)
            np.testing.assert_allclose(f,t[m.target,idx],atol=1.e-10)


class Numerical(unittest.TestCase):
    def test_weighted_directions(self):
        rng=np.random.default_rng(49)
        for n in (1,2,6,16,32):
            J=rng.normal(size=(n,7))
            Q=J@J.T
            f=rng.uniform(size=n)
            z=dual(Q,f)
            a=Q@z+f
            self.assertAlmostEqual(sum(z),1.,places=10)
            self.assertGreaterEqual(min(z),0.)
            self.assertLess(z@a-min(a),1.e-8)

    def test_weakest_user(self):
        model=Downlink([4,5],[2,2],8)
        v=np.random.default_rng(0).uniform(-np.pi,np.pi,(7,model.size))
        for mu in [3.,.025,1.e-16]:
            value,g=model.batch(v,mu)
            for i,x in enumerate(v):
                score,_=model.choose(x)
                self.assertAlmostEqual(min(score),value[i],places=12)
                r,d=model.smooth(x,mu)
                self.assertTrue(np.isfinite(r))
                np.testing.assert_allclose(d,g[i],atol=1.e-9)
        self.assertLess(model.finite(v[2]),1.e-6)
        z,_=optimize(model,count=18,steps=6,top=2,cap=40)
        self.assertGreaterEqual(z['score']+1.e-8,z['screening']['best'])

    def test_sensing_derivatives(self):
        for ref in [DECLARED,RECOVERED]:
            m=Echo(scene(),ref)
            self.assertLess(max(check_corr(m)),1.e-5)
            a=chirp(scene())
            z=m.metrics(a,analytic_schedule(scene()))
            self.assertGreaterEqual(m.metrics(a)['worst']+1.e-8,z['worst'])

    def test_projection(self):
        f=np.array([0.,1.,99.])
        w=np.full(3,1./3)
        for rho in (.02,.1,1.,100.):
            v,a,q=envelope(f,w,rho)
            np.testing.assert_allclose(a,np.maximum(0.,w+rho*(q-f)),atol=1.e-11)
            self.assertAlmostEqual(sum(a),1.,places=11)

    def test_prior_scale(self):
        j=read(HERE/'source-facts.json')
        self.assertEqual(len(j['comm']),6)
        self.assertAlmostEqual(RECOVERED,j['sensing'][0]['echo'],places=14)
        self.assertAlmostEqual(10*np.log10(RECOVERED/DECLARED),20.0035994796777,places=10)
        self.assertEqual(sum(z['samples']for z in j['patterns']),108000)
        self.assertTrue(all(abs(v['matched']-v['exact_assignment'])<1.e-7 for v in j['prior']))

    def test_finite_equal_aperture(self):
        x=scene()
        x['ms2']=x['ms1']
        model=Echo(x)
        self.assertIsNone(chirp(x))
        self.assertEqual(model.offsets,1)
        q=model.metrics(np.zeros(model.size))
        self.assertLessEqual(q['worst'],-10*np.log10(model.k-1)+1.e-8)

    def test_recovered_loop_order(self):
        from loop_checks import evaluate
        q=evaluate()
        self.assertAlmostEqual(q['short']['start_of_last'],10**-5.9,places=14)
        self.assertGreater(q['automatic'],190)
        self.assertAlmostEqual(q['illustration']['best'],2.)

    def test_repeated_seed(self):
        m=Echo(scene())
        def draw(n):return np.vstack([x for _,x in random_starts(m,10,chunk=n)])
        np.testing.assert_array_equal(draw(5),draw(3))
        seed=241219071
        for _ in range(1+m.k*m.offsets):seed=16807*seed%2147483647
        self.assertAlmostEqual(draw(10)[0,0],2*np.pi*seed/2147483647,places=14)


if __name__=='__main__':unittest.main()
