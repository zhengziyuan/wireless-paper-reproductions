"""All six methods, two sample populations and both external annotations."""
from pathlib import Path
from copy import deepcopy
import sys
import unittest
HERE=Path(__file__).resolve().parent
CH=HERE.parent
H9=CH.parent/'hotspot-fig9-20261229'
sys.path[:0]=list(map(str,(CH,H9/'aperture',H9)))
from effect import pages,summarize,read,expand,KEYS,cluster_band,TAILS,RADIUS
from bisect import bisect_left,bisect_right
import math
from results import rates_csv,match
from contrast import chart,data


class Contrast(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bank=pages()

    def test_all(self):
        q=summarize(self.bank)
        match(q,read(HERE/'summary.json'))
        for l in ('py','mt'):
            self.assertEqual(q[l]['full']+len(q[l]['failed']),1000)
            rows=[expand(t,l,reused_direct=False)for t in self.bank[l]]
            self.assertEqual((HERE/(l+'.csv')).read_text('utf8'),rates_csv(rows))
            for key,row in q[l]['figure7'].items():
                self.assertEqual(set(t['assignment']for t in row.values()),{'file','caption'})
                self.assertIn(key,('7a','7b'))

    def test_coverage(self):
        self.assertEqual(TAILS,192)
        self.assertAlmostEqual(TAILS*math.exp(-2000*RADIUS**2),.05,places=13)
        q=read(HERE/'summary.json')
        raw=data(self.bank,CH)
        seen=0
        for lane in ('mt','py'):
            for block in q[lane]['figure7'].values():
                for db,v in block.items():
                    self.assertLessEqual(v['excluded']['allow_all_caps'],v['excluded']['population'])
                    self.assertLessEqual(v['excluded']['population'],12-v['overlap'])
                    self.assertEqual(v['capped_channels'],len(q[lane]['failed']) if db=='10' else (19 if lane=='py' else 15))
                    for key,row in v['cdf'].items():
                        rates=raw[key,int(db),lane]
                        for p in row:
                            self.assertEqual(p['known_below_interval'],bisect_left(rates,p['reading']-p['allowance']))
                            self.assertEqual(p['known_through_interval'],bisect_right(rates,p['reading']+p['allowance']))
                            self.assertEqual(p['bands'],cluster_band(p,v['capped_channels']))
                            seen+=2
        self.assertEqual(seen,TAILS)
        example=dict(n=6000,total=6000,p=.5,known_below_interval=3400,known_through_interval=3600)
        self.assertEqual(cluster_band(example,10)['population'],'below')
        self.assertEqual(cluster_band(example,10)['allow_all_caps'],'undecided')
        with self.assertRaises(ValueError):
            cluster_band(dict(example,n=5999),0)

    def test_source_only(self):
        from label_check import replay,compare
        v=replay()
        native=read(HERE/'native-source.json')
        self.assertEqual(native['source_tests'],35)
        self.assertLess(native['error'],1e-12)
        self.assertEqual([v['consistent'][k]for k in ('file','caption')],native['intersections'])
        self.assertEqual([k for k,z in v['bars'].items()if z['to_total']['disjoint']],['TwoStage'])
        x=read(CH/'user-readings.json')
        x['7a']['means'][1]+=.1
        with self.assertRaises(ValueError):
            compare(x,read(CH/'reference.json'))
        for i,key in enumerate(('py','mt')):
            s=read(HERE/'summary.json')[key]['figure7']
            for j,mode in enumerate(('file','caption')):
                relevant=[point for panel in s.values()for point in panel.values() if point['assignment']==mode]
                self.assertEqual(sum(t['excluded']['population']for t in relevant),native['excluded'][i][j])
                self.assertEqual(sum(t['excluded']['allow_all_caps']for t in relevant),native['allow_capped'][i][j])

    def test_first_updates(self):
        from first_beams import replay,stats
        v=replay()
        self.assertEqual(v['updates'],3000)
        self.assertEqual(v['minimum_power_solves'],2000)
        example=read(HERE/'controls-0000.json')[0]
        with self.assertRaises(ValueError):
            stats([example],['0'*64])
        example[3][2][1]+=.001
        with self.assertRaises(ValueError):
            stats([example],[example[1]])

    def test_chart(self):
        view=chart(data(self.bank,CH),read(CH/'user-readings.json'))
        self.assertEqual((HERE/'comparison.svg').read_text('utf8'),view)

    def test_truncated(self):
        trial=deepcopy(self.bank['py'][0])
        trial[5][KEYS.index('qt_calls')]-=1
        with self.assertRaises(ValueError):
            expand(trial,'py',reused_direct=False)

    def test_renumbered(self):
        t=self.bank.copy()
        t['mt']=t['mt'][1:]+t['mt'][:1]
        with self.assertRaises(ValueError):
            summarize(t)


if __name__=='__main__':
    unittest.main()
