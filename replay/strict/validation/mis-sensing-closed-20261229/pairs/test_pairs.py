import unittest
from combined import *


def close(a,b):
    if isinstance(a,dict):
        need(a.keys()==b.keys(),'fields')
        for k,v in a.items():close(v,b[k])
    elif isinstance(a,list):
        for u,v in zip(a,b,strict=True):close(u,v)
    elif isinstance(a,float):need(math.isclose(a,b,abs_tol=1e-8,rel_tol=1e-11),'numerical mismatch')
    else:need(a==b,'exact entry')


class Envelope(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a,cls.b,cls.c,cls.d=sources()
        cls.tables=[read(HERE/f'layout-{i:02d}.json')for i in range(1,52)]
        cls.report=read(HERE/'bounds.json')

    def test_power_tables(self):
        ordered=events=0
        for i,(u,v,obs)in enumerate(zip(groups(self.a,self.b),self.tables,read(HERE/'native.json'),strict=True),1):
            full=amplitudes(u)
            close(v,full)
            n=v['shifts']**2*len(v['pairs'])
            self.assertEqual((obs['id'],obs['compared'],obs['events']),(i,n,n*u[0]**2))
            self.assertTrue(0<=obs['peak']<1e-8)
            ordered+=n;events+=obs['events']
        self.assertEqual((ordered,events),(206100,36696276))

    def test_bounds(self):
        q=assessment(self.tables,self.a,self.b)
        close(self.report,q)
        v=combine(self.tables,self.a,self.b,self.c,self.d,q)
        close(read(HERE/'summary.json'),v)
        self.assertEqual((q['previously'],q['excluded'],len(q['readings'])),(140,145,212))
        self.assertEqual(len(v['fig15']),24)
        self.assertTrue(all(x['gap']>16.75 for x in v['fig15']))
        for j,(r,row)in enumerate(zip(q['preprint']+q['revised'],read(HERE/'schedules.json'),strict=True),1):
            self.assertEqual(j,row[0])
            self.assertLess(abs(row[1]-r['bound']),1e-8)
            self.assertLessEqual(abs(row[2]-abs(row[1]-r['bound'])),1e-10)
            self.assertGreaterEqual(row[3],0)

    def test_small_assignments(self):
        # Exhaustion includes repeated offsets and equal edge scores.
        rng=np.random.default_rng(4834)
        for k in (2,3,4):
            for u in (1,3,8):
                s=np.zeros((k,2))
                edges={ij:rng.integers(0,8,size=(u,u))for ij in itertools.combinations(range(k),2)}
                scores=[min(q[t[i],t[j]]for (i,j),q in edges.items())
                    for t in itertools.product(range(u),repeat=k)]
                for level in range(9):
                    valid=threshold(s,edges,level)
                    self.assertEqual(valid is not None,level<=max(scores))
                    if valid is not None:
                        self.assertTrue(all(z[valid[i],valid[j]]>=level for (i,j),z in edges.items()))

    def test_two_components(self):
        # With one component all residual phases can vanish together.
        for n in (1,2,7,9):
            amp=event_sweep(np.array([[-np.pi],[2.43],[np.pi],[0.0]]),np.array([n]))
            np.testing.assert_allclose(amp,n,rtol=0,atol=1e-12)
        # Opposite phase differences on two isolated sites allow sqrt(2).
        out=event_sweep(np.array([[0.,np.pi]]),np.array([1,1]))
        self.assertAlmostEqual(float(out[0]),math.sqrt(2.),places=12)


if __name__=='__main__':
    unittest.main()
