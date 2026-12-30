"""Independent controls for the pair construction and the public coordinates."""
from copy import deepcopy
import unittest
import numpy as np
from panels import HERE,analysis,read,configurations,validate
from limits_chart import limits
from power_limits import apply_limits,smooth,system,start_comparison
from pair_users import optimum,components,envelope,wrap
from verify_communications import compare


class Panels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=read(HERE/'references.json')
        cls.native=read(HERE/'two-native.json')
        cls.pair=read(HERE/'two.json')
        cls.result=read(HERE/'assessment.json')

    def test_stored(self):
        actual=analysis(self.data,self.pair,self.native)
        actual['starts']=start_comparison(self.pair)
        actual.update(apply_limits(actual,read(HERE/'weights.json'),read(HERE/'native-limits.json')))
        compare(actual,self.result,1.e-9)
        self.assertEqual(len(list(configurations(self.data))),756)
        self.assertEqual(limits(actual),(HERE/'model.svg').read_text(encoding='utf-8'))
        self.assertEqual(self.data['heatmaps'][0]['gains'][0],[1.27,1.56,1.75,1.78,1.78,1.79])
        self.assertEqual(self.data['heatmaps'][0]['gains'][-1],[1.38,1.73,2.04,2.08,1.72,1.0])
        self.assertEqual(sum(len(p['x'])*len(p['y'])for p in self.data['angles']),2880)

    def test_gradient(self):
        a=system([4,8,16])
        z=np.cos(np.arange(sum(a.shape)))
        direction=np.sin(.37*np.arange(len(z)))
        h=1.e-5
        for k in (8,64,512):
            _,g=smooth(z,a,k)
            val=(smooth(z+h*direction,a,k)[0]-smooth(z-h*direction,a,k)[0])/(2*h)
            self.assertLess(abs(g@direction-val),1.e-7)
        u=read(HERE/'weights.json')
        u[2]['v'][0]*=-1
        with self.assertRaises(ValueError):apply_limits({},u,read(HERE/'native-limits.json'))

    def test_equations(self):
        for first,second in [([1,2],[1,1]),([2,2],[2,2]),([1,5],[1,3]),([3,3],[2,2])]:
            q=optimum(first,second,(-44.,32.))
            self.assertAlmostEqual(max(map(max,q['snr'])),q['peak'],places=10)
            self.assertTrue(np.isfinite(q['snr']).all())
            if first==[1,2]:
                self.assertAlmostEqual(q['peak'],.04,places=11)
        self.assertEqual(components(5,[0,1,2],[2,3,4]),[[0,2,4],[1,3]])

    def test_uniform_angle_control(self):
        # A second derivative lower bound on each smooth interval gives
        # the uniform-grid upper bracket. The derivative jumps upward at seams.
        t=np.linspace(0.,np.pi*2,4097)
        for n,d in [([1,1],[0,np.pi]),([2,1],[0,0]),([4,2,1],[1.23,-2.1,-.95]),
                    ([64],[31.9]),([1,1,1,1],[0,0,np.pi,np.pi])]:
            n=np.asarray(n);d=np.asarray(d)
            score,_,_=envelope(n,d)
            raw=(np.cos(wrap(t[:,None]*n+d)/(2*n))*n).sum(axis=1).max()
            self.assertLess(abs(max(raw-score,0.)),1.e-10)
            self.assertLess(score-raw,1.e-10+sum(n)*t[1]**2/32)

    def test_degenerate_placements(self):
        for r in self.pair[3:6]:
            self.assertLess(np.max(abs(np.array(r['snr'])-40.96)),1e-9)
        for r in self.pair:
            table=np.array(r['snr'])
            self.assertLess(np.max(abs(table-table.T)),1.e-9)
            self.assertLess(np.ptp(np.diag(table)),1.e-9)

    def test_fail_closed(self):
        q=deepcopy(self.pair)
        q[0]['state']['theta'][0]=[0,0]
        with self.assertRaises(ValueError):validate(q,self.native)
        q=deepcopy(self.native)
        q[-1]['table'][-1][-1]+=.01
        with self.assertRaises(ValueError):validate(self.pair,q)
        q=deepcopy(self.data)
        q['splits'][0]['y'][3][0]+=.01
        with self.assertRaises(ValueError):analysis(q,self.pair,self.native)
        q=deepcopy(self.data)
        q['heatmaps'][1]['gains'][2][2]+=.01
        with self.assertRaises(ValueError):compare(analysis(q,self.pair,self.native),self.result)


if __name__=='__main__':
    unittest.main()
