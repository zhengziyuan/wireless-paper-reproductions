"""Fail-closed tests for the old Figure 9 rows and newly solved phase blocks."""
from copy import deepcopy
import unittest
from instant import *
from check_lift import verify, check_one


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a=read_batch(4000)
        cls.b=read_batch(8000)

    def test_population(self):
        a=summary(self.a,4000)
        b=summary(self.b,8000)
        self.assertEqual(a['failures'],[356,398,403,824])
        self.assertEqual(a['nonpasses'],a['failures'])
        self.assertEqual(a['executed']+b['executed'],1275)
        self.assertEqual(a['AO_phase_updates']+b['AO_phase_updates'],47705)
        self.assertEqual(a['optimal_inaccurate']+b['optimal_inaccurate'],130545)
        self.assertFalse(a['full_valid'] or b['full_valid'])
        self.assertIsNone(a['means'])
        self.assertIsNone(b['means'])

    def test_mutations(self):
        for item,k,j,v in [('observations',0,1,15.),('observations',5,8,1.),('observations',1,0,101.),
                           ('checks',1,0,1e-4),('checks',4,3,31),('stops',0,1,REL),
                           ('stops',0,2,0.),('stops',1,4,1e-5)]:
            row=deepcopy(self.a[0])
            row[item][k][j]=v
            with self.assertRaises(ValueError):
                check(row,0)
        row=deepcopy(self.a[356])
        row['flags'][-1]=True
        with self.assertRaises(ValueError):
            check(row,356)
        with self.assertRaises(ValueError):
            check(self.b[-1],279)

    def test_full_sdp(self):
        solved=verify()
        self.assertLess(max(solved),1e-7)
        native=read(HERE/'matlab-replay.json')
        self.assertEqual(native['sample_rows'],7650)
        self.assertLess(native['max_sum_error'],2e-11)
        self.assertLess(max(native['max_physical_error']),1e-8)
        self.assertLess(max(native['best_projection_error']),1e-7)
        self.assertEqual(native['indices'],[356,398,403,824])
        for i,g,h,score in zip(native['indices'],solved,native['dual_gap'],native['phase_score'],strict=True):
            close(g,h,'native SDP gap')
            close(score,read(HERE/f'phase-{i}.json')['report']['rounded'],'native randomized score')

    def test_continuations(self):
        import completed
        from solve_tail import calculate
        q=completed.verify()
        for index,values in zip(completed.IDS,q['replacements'],strict=True):
            self.assertEqual(values,calculate(index))
        self.assertEqual(q['completed'],1000)
        self.assertFalse(q['all_seven_apertures'])
        self.assertFalse(q['paper_pass'])
        self.assertEqual(q['phase_steps'],50)
        self.assertEqual(set(q['prefix_bounds']),{'398','403'})
        with self.assertRaises(ValueError):
            completed.validate_history([1.,1.,2.,2.],'premature')

    def test_dual(self):
        cfg=read(HERE/'setup.json')
        p=read(HERE/'recovery.json')['records'][0]
        z=read(HERE/'phase-356.json')
        z['report']['dual'][0]-=1
        with self.assertRaisesRegex(ValueError,'dual'):
            check_one(cfg,p,z)


if __name__=='__main__':
    unittest.main(verbosity=2)
