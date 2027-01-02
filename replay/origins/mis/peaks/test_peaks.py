"""Small deterministic tests for the Figure 4 fixed-schedule solvers."""
import copy
import unittest
import numpy as np
from exchange_step import simplex_subproblem
from floor_steps import signals,restore
from moving_peaks import moments
from peak_model import Grid,extract
from peak_report import read,ROOT,ORIGINS,sources,provenance
from peak_check import matrix,parse,derivative


class PeakTests(unittest.TestCase):
    def test_minimum_of_three(self):
        J=np.array([[1.,0.],[-1.,0.],[0.,1.]])
        c=np.array([0.,.4,1.])
        w,d,steps,gap=simplex_subproblem(J,c,np.eye(2),1.,np.zeros(3))
        np.testing.assert_allclose(w,[.6,.4,0.],atol=1.e-10)
        np.testing.assert_allclose(d,[.2,0.],atol=1.e-10)
        self.assertLess(abs(gap),1.e-9)

    def test_additional_floor(self):
        # max(min(x,y) - (x*x+y*y)/2), subject to x <= .12
        J=np.array([[1.,0.],[0.,1.],[-1.,0.]])
        c=np.array([0.,0.,.12])
        w,d,steps,gap=simplex_subproblem(J,c,np.eye(2),1.,np.array([.25,.75,0.]),2)
        np.testing.assert_allclose(w,[.88,.12,.76],atol=1.e-10)
        np.testing.assert_allclose(d,[.12,.12],atol=1.e-10)
        self.assertLess(abs(gap),1.e-9)

    def test_angular_derivatives(self):
        rng=np.random.default_rng(1359)
        v=np.exp(2j*np.pi*rng.random((4,20,20)))
        angles=np.array([[19.,36.],[29.,54.],[77.,47.],[54.,61.]])
        q=np.deg2rad(angles)
        f,g,H=moments(q,v)
        candidate=(matrix(angles)*v.reshape(4,400)).sum(axis=1)
        np.testing.assert_allclose(f,4.*np.log(abs(candidate)),atol=1.e-9)
        for direction in np.eye(2):
            step=2.e-7
            (a,A,_),(b,B,_)=[moments(q+d*step*direction,v)for d in (1.,-1.)]
            np.testing.assert_allclose((a-b)/(2.*step),g@direction,rtol=2.e-6,atol=1.e-6)
            np.testing.assert_allclose((A-B)/(2.*step),H@direction,rtol=2.e-6,atol=1.e-5)

    def test_echo_floor_derivatives(self):
        data=read(ROOT/ORIGINS['sinr851'])
        x,slots=extract(data)
        model=Grid(slots)
        beta=np.arange(1.,10.)/10.
        p=np.asarray(data['point']['desired'])
        h,J,B=signals(model,x,p,beta)
        self.assertLess(np.max(abs(h)),1.e-9)
        for layer in (slice(400),slice(400,None)):
            direction=np.zeros(656)
            direction[layer]=np.cos(np.arange(656)[layer])
            direction/=np.linalg.norm(direction)
            step=1.e-5
            (a,A),(b,C)=[signals(model,x+d*step*direction,p)for d in (1.,-1.)]
            np.testing.assert_allclose((a-b)/(2.*step),J@direction,atol=1.e-8)
            np.testing.assert_allclose(beta@(C-A)/(2.*step),B@direction,atol=1.e-8)
        z=x-.001*J[0]
        self.assertLess(min(signals(model,z,p)[0]),-1.e-8)
        trial,iterations,residual=restore(model,z,p)
        self.assertGreater(residual,-1.e-10)

    def test_false_angular_witness(self):
        q=read(ROOT/'grid-pilot.json')
        test=copy.deepcopy(q['test'])
        test['active'][0]['log_ratio']+=.01
        with self.assertRaisesRegex(ValueError,'angular witness'):
            derivative(parse(q['phi']),parse(q['theta']),q['point']['slots'],
                       test,'grid',q['point']['min_db']*np.log(10.)/10.)

    def test_false_protection(self):
        records=sources()
        q=copy.deepcopy(records['floor851_warm'])
        q['test']['floor']['minimum'][2]*=.95
        with self.assertRaisesRegex(ValueError,'original echo thresholds'):
            provenance('floor851_warm',q,records)


    def test_tight_sector_voltage(self):
        from tight_sector import voltage,high_field,exact_cells,bound,VOLT
        rng=np.random.default_rng(704)
        v=np.exp(2j*np.pi*rng.random((20,20)))
        xy=np.array([[0.,30.],[22.5,60.],[26.8125,37.25],[90.,69.999]])
        field,da,dp=voltage(xy,v)
        trusted=np.array([high_field(exact_cells(v),q)for q in xy])
        ordinary=matrix(xy)@v.ravel()
        np.testing.assert_allclose(abs(field),trusted,atol=VOLT,rtol=0.)
        np.testing.assert_allclose(abs(ordinary),trusted,atol=VOLT,rtol=0.)
        for direction,exact in zip(np.eye(2),(da,dp),strict=True):
            h=1.e-6
            (p,*_),(n,*_)=[voltage(xy+t*np.rad2deg(h)*direction,v)for t in (1.,-1.)]
            np.testing.assert_allclose((p-n)/(2.*h),exact,atol=1.e-5,rtol=0.)
        boxes=np.array([[1.,33.,2.,33.5],[64.515,58.125,64.517,58.126]])
        _,_,upper=bound(boxes,v)
        for rect,hi in zip(boxes,upper,strict=True):
            probe=rect[:2]+rng.random((30,2))*(rect[2:]-rect[:2])
            self.assertLess(max(abs(matrix(probe)@v.ravel())),hi)

    def test_exclusion_and_one_sided_limits(self):
        from tight_sector import sector,snap
        from peak_check import DIRECTIONS
        az,polar=np.meshgrid(np.linspace(0.,90.,25),np.linspace(30.,70.,25))
        for a,p in DIRECTIONS:
            blocks=sector((a,p))
            legal=(abs(az-a)>=22.5)|(abs(polar-p)>=10.)
            covered=np.zeros_like(legal)
            for lo,d,hi,u in blocks:
                covered|=(az>=lo)&(az<=hi)&(polar>=d)&(polar<=u)
            np.testing.assert_array_equal(covered,legal)
            with self.assertRaisesRegex(ValueError,'one-sided competitor'):
                snap(np.array([a,p]),blocks)
        # A finite scan excludes the exact guard edge. Its limiting
        # continuous value belongs in the supremum of the open exterior.
        p=np.array([22.5,50.])
        np.testing.assert_array_equal(p,snap(p,sector((45.,50.))))

    def test_weakest_echo_and_minimum_sinr(self):
        from peak_check import services,array,DB
        data=read(ROOT/'floor851-fixed.json')
        phi,theta=parse(data['phi']),parse(data['theta'])
        W=np.array([array(phi,theta,k).ravel()for k in data['point']['slots']])
        v=services(W)
        P=np.array(data['point']['target_power'])
        ratio=P.diagonal()/(1.+P.sum(axis=1)-P.diagonal())
        np.testing.assert_allclose(v['sinr'],ratio,atol=1.e-10,rtol=0.)
        self.assertAlmostEqual(v['minimum_sinr_db'],DB*np.log(min(ratio)),places=9)
        self.assertEqual(int(np.argmin(v['power'])),7)
        self.assertEqual(int(np.argmin(v['sinr'])),7)

    def test_trust_shift(self):
        from active_polish import trust_metric
        spectrum=np.array([-.4,.01,1.3])
        g=np.array([.11,-.4,.2])
        M,shift=trust_metric(spectrum,np.eye(3),g,.3)
        self.assertGreater(shift,.4)
        self.assertAlmostEqual(float(np.linalg.norm(M@g)),.3,places=9)
        np.testing.assert_allclose(np.diag(spectrum+shift)@M,np.eye(3),atol=1.e-12)


if __name__=='__main__':unittest.main()
