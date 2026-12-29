"""Positive, negative and data-integrity controls for the chapter comparison."""
import json
import unittest
from copy import deepcopy
from chapter_summary import (HERE, load_rows, read, recompute, verify_rows, compare, native_coverage,
                             supplement, ORDER, iterations, figure9)
from chapter_example import confirm
from bounds import intervals


class Chapter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=load_rows()
        cls.measured=read(HERE/'comparison.json')
        cls.extra=read(HERE/'extensions.json')
        cls.panels=read(HERE/'native-panels.json')
        cls.native=read(HERE/'native-case.json')

    def test_complete(self):
        t=json.loads(json.dumps(recompute(),allow_nan=False))
        self.assertEqual(t,self.measured)
        self.assertEqual(t['population'],1000)
        self.assertEqual(t['diagnostics']['rows'],dict(saved=330,repaired=23,new=647))
        self.assertEqual(t['diagnostics']['original']['unconfirmed'],23)
        self.assertEqual(len(t['diagnostics']['original']['nonpasses']),28)
        self.assertFalse(t['primary']['full_valid'])
        self.assertIsNone(t['primary']['means'])
        self.assertEqual(t['matlab']['lifts'],23)
        self.assertEqual(t['matlab']['native_samples'],1)

    def test_streams(self):
        from run_one import verify_starts,position
        cfg=read(HERE/'configuration.json')
        starts=read(HERE/'pcg64.json')
        verify_starts(starts,self.rows,cfg)
        self.assertEqual(position(353,starts,self.rows,cfg),read(HERE/'sample-353.json')['prior'])
        starts[1][1]=starts[0][1]
        with self.assertRaises(ValueError):
            verify_starts(starts,self.rows,cfg)

    def test_examples(self):
        data=[read(HERE/(tag+'.json'))for tag in ('configuration','point-12','recovery-12','sample-353')]
        _,q=confirm(data[0],self.rows,*data[1:])
        self.assertLessEqual(q['restored_gap'],1.e-7)
        self.assertLessEqual(q['new_diagnostics']['sdp_gap'],1.e-7)

    def test_early_stop(self):
        data=deepcopy(self.rows[:1])
        data[0]['traces'][2][1]=data[0]['traces'][2][0]
        with self.assertRaises(ValueError):
            verify_rows(data)

    def test_protected_user(self):
        data=deepcopy(self.rows[:1])
        data[0]['observations'][0][8]=0.
        with self.assertRaises(ValueError):
            verify_rows(data)

    def test_missing_index(self):
        with self.assertRaises(ValueError):
            verify_rows(self.rows[1:2])

    def test_interrupted_sample(self):
        data=deepcopy(self.rows[:13])
        data[12]['original_failure']['flags'][0]=True
        with self.assertRaises(ValueError):
            verify_rows(data)

    def test_do_not_replace_cap(self):
        early=deepcopy(self.rows[:42])
        early[41]['flags']=[True]*5
        with self.assertRaises(ValueError):
            verify_rows(early)
        rec=deepcopy(self.extra['41']['python'])
        rec['iterations']=5000
        with self.assertRaises(ValueError):
            supplement(rec,self.rows[41])


    def test_wrong_dimension(self):
        first=deepcopy(self.panels)
        first[0]['states']-=1
        with self.assertRaises(ValueError):
            native_coverage(self.rows,self.extra,first,self.native)

    def test_probability(self):
        d=intervals([1.,1.,4.,8.],4,.5,1.,0.)
        self.assertEqual(d['known_quantile'],1.)
        self.assertEqual(d['cdf_at_reading'],[.5,.5])
        self.assertEqual(d['decision'],'overlap')
        u=intervals([1.,4.],4,.9,8.,.2)
        self.assertEqual(u['possible_quantile'],[4.,None])
        self.assertEqual(u['decision'],'unresolved')

    def test_caption_conflict(self):
        t=self.measured['endpoints']['figure7']
        self.assertEqual((t['7a']['by_file'],t['7a']['by_caption']),(20,10))
        self.assertEqual((t['7b']['by_file'],t['7b']['by_caption']),(10,20))
        self.assertEqual(t['7a']['legend']['estimates'],t['7b']['legend']['estimates'])
        self.assertNotEqual(t['7a']['legend']['readings'],t['7b']['legend']['readings'])


if __name__=='__main__':
    unittest.main()
