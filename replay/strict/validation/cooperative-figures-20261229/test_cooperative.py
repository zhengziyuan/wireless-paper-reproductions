"""Regression and falsification cases for the public scalar replay."""
from copy import deepcopy
import math
import unittest

from compare import HERE, LANES, key, load, summary
from identities import verify
from figures import all_charts
from links import condition
from read_vector import value


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.user=load('per-user.json')
        cls.journal=load('journal.json')
        cls.result,cls.rows,cls.cross=summary(cls.user,cls.journal)

    def test_matlab(self):
        m=load('matlab-check.json')
        self.assertLess(m['max_table_discrepancy'],5e-11)
        self.assertEqual((m['values'],m['conditional_scalars'],m['joint_pairs'],m['historical_bar_readings']),
                         (2256,192,96,36))
        self.assertEqual(m['new_solves'],0)
        self.assertFalse(m['original_timing_reproduced'] or m['paper_pass'])
        self.assertEqual(len(m['maxima']),11)
        for fig,row in enumerate(m['maxima'],2):
            p=self.result['groups'][str(fig)]
            for k,v in zip(('python_minus_journal','matlab_minus_journal','matlab_minus_python'),row,strict=True):
                self.assertAlmostEqual(v,p[k]['max_abs'],places=10)

    def test_main_comparison(self):
        u=self.result['figures_4_5']
        self.assertEqual(u['n'],192)
        for lang in LANES:
            self.assertEqual(u[lang]['within_one_eps_step'],17)
        self.assertGreater(u['python']['minus_journal']['max_abs'],0.47)
        self.assertGreater(self.result['groups']['11']['matlab_minus_python']['max_abs'],5)
        self.assertFalse(self.result['paper_pass'] or self.result['reference_pass'])

    def test_bad_input(self):
        for mode in ('duplicate','negative','missing','wrong_users','rate_source','unit'):
            q=deepcopy(self.user)
            r=q['rows'][0]
            if mode=='duplicate':
                q['rows'][1]=r
            elif mode=='negative':
                r['matlab'][0]=-1
            elif mode=='missing':
                q['rows'].pop()
            elif mode=='wrong_users':
                next(a for a in q['rows'] if a['figure']==4)['python'].pop()
            elif mode=='rate_source':
                q['rows'][-1]['python'][0]+=1e-7
            elif mode=='unit':
                r['bank_id']='kN0-INR001'
            with self.subTest(mode=mode),self.assertRaises(ValueError):
                summary(q,self.journal)

    def test_graphic(self):
        self.assertEqual(value([0,2],[1,3],1,0.002),(2.,'segment'))
        self.assertEqual(value([0,2],[1,3],1.999,0.002),(3,'vertex'))
        with self.assertRaises(ValueError):
            value([0,2],[1,3],3,0.002)
        charts=all_charts()
        self.assertEqual(len(charts),11)
        for name,svg in charts.items():
            self.assertEqual(svg,(HERE/name).read_text('utf8'))

    def test_diagnostics(self):
        self.assertEqual(len(verify()),4)
        stats,conditional,checks=condition(self.user,self.journal)
        self.assertEqual((len(conditional),len(checks)),(48,106))
        self.assertTrue(stats['conditional_only'])
        self.assertFalse(stats['replaced_U2'])
        self.assertLess(self.result['figures_11_12_conditional']['six_user_tight_bound_max_abs'],.0011)
        self.assertTrue(all(math.isfinite(q['journal_ratio']) for q in self.cross))


if __name__=='__main__':
    unittest.main()
