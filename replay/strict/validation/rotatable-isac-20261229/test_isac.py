"""Check retained outcomes, comparing arithmetic at the same fixed inputs."""
from copy import deepcopy
from decimal import Decimal as D, localcontext
import math
import unittest

from fields import evaluate, load, SCHEMES
from decisions import audit, examine
from stops import verify
from historical import replay_history


class TestISAC(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=load('endpoints.json')
        cls.snapshot=load('trials.json')
        cls.q=audit(cls.data,cls.snapshot)

    def test_population(self):
        rows=self.q['endpoints']
        self.assertEqual(len(rows),30)
        self.assertEqual(sum(r['returned'] for r in rows),27)
        self.assertEqual(sum(r['stored_full_stop'] is True for r in rows),15)
        self.assertEqual([(r['case'],r['ordinal']) for r in rows if not r['returned']],
                         [('045',1),('145',1),('145',2)])
        self.assertEqual([(r['lane'],r['ordinal']) for r in rows if r['case']=='014' and
                          not r['stored_full_stop']],[('python',3),('python',5),('matlab',3),('matlab',5)])
        self.assertFalse(self.q['full_paper_pass'])

    def test_native(self):
        saved=load('diagnostics.json')
        m=load('matlab-check.json')
        self.assertEqual(m['available'],27)
        self.assertLess(max(m['max_scaled_errors']),1e-7)
        self.assertEqual(m['historical_accepts'],[1,0])
        self.assertEqual(m['accepts_from_retained_precision'],[15,69])
        iterator=iter(m['utility_rate_nmse'])
        for a,b in zip(self.q['endpoints'],saved['endpoints'],strict=True):
            self.assertEqual(a.keys(),b.keys())
            if not a['returned']:
                continue
            for k,v in zip(('utility','rate','nmse'),next(iterator),strict=True):
                self.assertAlmostEqual(a[k],v,delta=1e-7)
                self.assertAlmostEqual(a[k],b[k],delta=1e-7)
        self.assertIsNone(next(iterator,None))

    def test_block_vs_final(self):
        inner=self.q['blocks014']
        self.assertEqual(len(inner),36)
        for i in (1,2):
            self.assertLess(max(a['residual'] for a in inner[i::3]),1e-6)
        final=self.q['endpoints'][0]
        self.assertGreater(final['phase_rms'],1e-6)
        self.assertGreater(final['rotation_pg'],1e-6)
        self.assertGreater(final['w_tangent_residual'],2.5)

    def test_precision(self):
        for digits in (80,100):
            reference=load(f'isac-mp{digits}.json')
            for k,case,name,original,mp in [('pga014','014','rotation',1,15),('rcg045','045','phase',0,69)]:
                row=self.q[k]
                self.assertEqual((row['old_accepts'],row['high_accepts']),(original,mp))
                other=reference[case]
                self.assertEqual(other['accepted'],mp)
                with localcontext() as ctx:
                    ctx.prec=110
                    for actual,trial in zip(other['values'],self.snapshot[name]['trials'],strict=True):
                        self.assertLess(abs(D(actual)-D(trial['mp'+str(digits)])),D(10)**(12-digits))
        q=self.q['rcg045']['rows'][11]
        self.assertLess(q['stored_change'],0)
        self.assertGreater(q['physical_change'],q['required'])
        self.assertFalse(self.q['historical_suffix_converged'])
        for a in load('qcqp014-replay.json'):
            self.assertLess(a['lower_eigenvalue'],0)
            self.assertGreater(a['sensing_shift'],0)
            self.assertLess(a['structured_power'],a['cap'])
            self.assertGreater(a['dense_p_power'],400)

    def test_wrong_slope(self):
        changed=deepcopy(self.snapshot['phase'])
        changed['slope']=-1
        with self.assertRaises(ValueError):
            examine(self.data['scenes']['045'],changed,True)

    def test_cold(self):
        records=verify()
        def total(key):
            return sum(a['counts'].get(key,0) for a in records)
        self.assertEqual((total('phase_cap'),total('rot_cap'),total('small_step_above')),(1499,27,1465))
        self.assertEqual(total('qcqp'),130808)

    def test_earlier(self):
        earlier=replay_history()
        self.assertEqual(earlier['available_states'],285)
        self.assertEqual(earlier['full_stop_cases'],14)
        self.assertEqual(earlier['reference_misses'],[[14,2],[14,3],[14,4],[49,3],[59,2]])


if __name__=='__main__':
    unittest.main()
