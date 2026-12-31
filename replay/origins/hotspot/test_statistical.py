"""Check the historical and corrected ledgers without reading private files."""
import unittest
import numpy as np
import statistical
import instant_history
import history_panels
from audit import get,groups
from single_beam import physical,result


class Historical(unittest.TestCase):
    def test_available(self):
        t=statistical.main()
        self.assertEqual(sum(s['match']for s in t['totals'].values()),50)
        self.assertEqual(sum(s['available']for s in t['totals'].values()),51)
        self.assertEqual(len(t['all_runs']),41)
        self.assertEqual(sum(s['n']for s in t['all_runs']),2050)

    def test_checkpoint(self):
        rows=get('statistical.json')['beam_replay']
        s=next(a for a in rows if a['id']=='S08')
        self.assertAlmostEqual(s['display'],7.546246,places=5)
        self.assertAlmostEqual(s['sinr'],7.20917,places=5)
        self.assertLess(s['protected'],.5)
        self.assertFalse(s['same_phase'])
        later=[r for r in rows if r['kind']!='early']
        self.assertEqual(len(later),11)
        self.assertTrue(all(abs(r['display']-r['sir'])<1.e-8 for r in later))
        self.assertFalse(any(r['meets_target']for r in later))

    def test_instantaneous(self):
        q=instant_history.main()
        self.assertEqual((q['files'],q['sources']),(174,382))
        self.assertEqual((q['numeric_matches'],q['trace_matches']),(47,36))
        self.assertEqual(q['beams']['linked'],148)
        self.assertEqual(q['beams']['unlinked'],15)
        self.assertEqual(q['beams']['no_numeric_beam'],11)
        self.assertTrue(all(v['raw']>=v['distinct']for v in q['methods'].values()))

    def test_axes(self):
        q=history_panels.main()
        for group,values in [('cdf',(4,12)),('series',(7,10)),('8a',(35,36)),('8b',(7,18)),('9',(11,21))]:
            rows=q[group] if group in q else [z for z in q['axes']if z['panel']==group]
            known=[z['within']for z in rows if z.get('within')is not None]
            self.assertEqual((sum(known),len(known)),values)

    def test_single_user(self):
        x=physical(get('scenes.json')[0],20)
        a,_=result(x,1,15,np.ones(25))
        b,_=result(x,1,15,np.ones(25),scaled=True)
        self.assertAlmostEqual(a['zero'],3.658807,places=5)
        self.assertLess(a['rate'],a['zero'])
        self.assertAlmostEqual(a['rate'],b['rate'],places=7)


class Corrected(unittest.TestCase):
    def test_cases(self):
        t=get('admission.json')['admission']
        self.assertEqual(len(t),54)
        self.assertEqual([sum(i['feasible']for i in t if i['profile']==k)
                          for k in ('historical','common','high')],[14,18,1])
        self.assertTrue(all(i['lower']>25 and i['psd']>0 for i in t if not i['feasible']))

    def test_capped(self):
        caps=[]
        for y,_ in groups():
            rows=get('runs/entries-{profile}-{db}-{U}.json'.format(**y))
            caps.extend((y['profile'],y['db'],y['U'],m,r['index'])for m,z in rows.items()for r in z if not r['stopped'])
        self.assertEqual(caps,[('common',0,3,'TwoStage',i)for i in (15,23)])

    def test_service(self):
        for t,_ in groups():
            for q in t['scheduled'].values():
                own=np.array(q['rates'])*q['weights']
                self.assertAlmostEqual(q['sum'],sum(own),places=8)
                self.assertLess(float(np.ptp(own)),1.e-8)
                self.assertGreater(float(np.min(own)),0)
            self.assertTrue(t['polish_pass'])
            self.assertEqual(t['draws'],1000)

    def test_independent(self):
        q=get('checks.json')
        a,b=q['matlab'],q['python']
        self.assertEqual((a['states'],a['trials']),(165,165000))
        self.assertEqual(b['sampled'],a['trials'])
        self.assertLess(max(a[k]for k in ('moments','mc','paired','feasibility')),1.e-7)
        self.assertLess(max(b['maximum_differences']),1.e-5)
        self.assertEqual((b['passes'],b['attempts']),(4948,4950))


if __name__=='__main__':unittest.main()
