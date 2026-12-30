import unittest
from show_ris import *


def archive():
    return [(read(HERE/f'power-{lane}.json'),read(HERE/f'counts-{lane}.json')) for lane in ('python','matlab')]


class Active(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=archive()
        cls.ref=read(HERE.parent/'figure15.json')
        cls.result=read(HERE/'summary.json')
        cls.answers=read(HERE/'discrete.json')
        cls.fresh=read(HERE/'native.json')

    def test_exhaustion(self):
        # The two adaptive searches use independent starting points for the sector checks.
        # The number of visits can vary at coincident angular events.
        for data,ans in zip(self.data,self.answers,strict=True):
            exact=all_cases(*data)
            for z,q in zip(exact,ans,strict=True):
                k=q['target'];b=q['bits']
                self.assertEqual(tuple(z[s]for s in ('figure','x','target','bits')),(q['figure'],q['x'],k,b))
                U=steering()if q['figure']==15 else directions(q['x'])
                p=alpha(q['x'] if q['figure']==15 else 30)
                h=U[[k]+[j for j in range(len(U)) if j!=k]]
                digits=np.array(q['phase'])
                self.assertTrue(np.all((0<=digits)&(digits<(1<<b))))
                self.assertEqual(digits.shape,(100,))
                v=np.exp(2j*np.pi*digits/(1<<b))
                self.assertAlmostEqual(float(gain(h@v,p)),q['value'],places=10)
                self.assertAlmostEqual(z['value'],q['value'],places=10)
                self.assertAlmostEqual(z['threshold'],q['threshold'],places=9)
                self.assertGreater(q['visits'],0)

    def test_cross(self):
        for r,t in zip(self.fresh['power'],self.data[0][0],strict=True):
            self.assertEqual(r[:3],[t[k]for k in ('dbm','target','bits')])
            self.assertLess(max(r[3:6]),1e-9)
        for r,t in zip(self.fresh['counts'],self.data[0][1],strict=True):
            self.assertEqual(r[:3],[t[k]for k in ('count','target','bits')])
            self.assertLess(max(r[3:]),1e-9)
        v=compare_choices(self.data,self.answers,self.ref,self.fresh['coarse'])
        q=compare_choices(self.data,self.answers,self.ref,self.fresh['fine'])
        self.assertLess(max(v['max_discrete_error'],q['max_discrete_error']),1e-9)
        self.assertLess(v['max_continuous_interval'],1e-7)
        self.assertEqual(v['enumeration_totals'],self.result['enumeration_totals'])
        self.assertEqual(q['enumeration_totals'][-1],self.result['fine_visits'])
        for r,y in zip(v['rows'],self.result['rows'],strict=True):
            self.assertEqual(set(r),set(y))
            for key,t in y.items():
                if isinstance(t,float):self.assertAlmostEqual(t,r[key],places=8)
                else:self.assertEqual(t,r[key])
        self.assertEqual(sum(x.get('excess',0)>18.21 for x in v['rows']),18)
        self.assertEqual(chart(self.result).encode(),(HERE/'comparison.svg').read_bytes())
        self.assertEqual(tabular(self.result).encode(),(HERE/'bounds.csv').read_bytes())

    def test_small_alphabets(self):
        # Check all 2^8 and 4^6 possible patterns, including tied projections.
        rng=np.random.default_rng(638)
        for bits,n in ((1,8),(2,6)):
            phases=np.exp(2j*np.pi*np.arange(1<<bits)/(1<<bits))
            words=np.array(list(product(range(1<<bits),repeat=n)))
            for c in (np.ones(n),np.arange(n),rng.normal(size=n)+1j*rng.normal(size=n)):
                raw=abs(phases[words]@c)
                value,v=support(c,bits)
                self.assertAlmostEqual(value,raw.max(),places=11)
                self.assertAlmostEqual(value,abs(c@v),places=11)
                for x in (value,value*.95):
                    key=lambda a:tuple((a-a[0])%(1<<bits))
                    found={key(w)for w in phase_candidates(c,bits,x)}
                    want={key(w)for w in words[raw>=x-1e-12]}
                    self.assertFalse(want-found)

    def test_reject_nonunit(self):
        bad=dict(self.data[0][0][0])
        bad['phase']=[[0.,0.]]*100
        with self.assertRaises(ValueError):evaluate(steering(),alpha(15),1,bad)


if __name__=='__main__':
    unittest.main()
