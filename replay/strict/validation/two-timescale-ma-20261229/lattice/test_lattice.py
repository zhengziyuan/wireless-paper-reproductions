"""Finite search, failure controls, physical replay and figure accounting."""
import copy
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
import unittest
sys.path[:0] = [str(Path(__file__).resolve().parent.parent),str(Path(__file__).resolve().parent.parent/'models')]
import numpy as np
from panel import BASE, check_case, raw, read, records, rerun, summarize_all
from portable import decode
from ranking import B, MODES, certify, partitions, product, screen
from old_gain import decode_one


class Grid(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=records()

    def test_all_summaries(self):
        out=summarize_all(self.rows,read(BASE.parent/'models/vectors.json'),read(BASE/'ordered.json'))
        self.assertEqual(out,read(BASE/'summary.json'))
        self.assertEqual(out['python']['full_settings'],7)
        self.assertEqual(out['matlab']['full_settings'],2)
        self.assertIsNone(out['matlab']['grid']['ZF'][2]['signed'])
        self.assertEqual(sum(s['different_sets'] for s in out['paired'].values()),82)
        self.assertFalse(out['paper_pass'])

    def test_exact_and_draws(self):
        for i in (0,3,50,100,178,207,449,500,550,578,600,649,699):
            rerun(i,self.rows[i],raw(i),True,True)

    def test_no_false_negative_on_all_126(self):
        for lane in ('python','matlab'):
            for m in MODES:
                o=decode(raw(0)[lane],m)
                i,j,x,y=partitions(tuple(map(tuple,o['compatible'])))
                bound=screen(o,m,i,j)(x,y)
                seen={}
                for a,b,h in zip(x,y,bound,strict=True):
                    ix=tuple(int(k) for k in (i[a],j[a],i[b],j[b]))
                    value=product(o,ix,m)
                    self.assertLessEqual(value*B**3,int(h))
                    seen[ix]=value
                self.assertEqual(set(seen),set(combinations(range(9),4)))
                best=max(seen.values())
                optimum=list(min(k for k,v in seen.items() if v==best))
                self.assertEqual(certify(o,m)['winner'],optimum)
                self.assertEqual(self.rows[0][lane][m]['winner'],optimum)
                worst=min(seen,key=seen.get)
                with self.assertRaisesRegex(ValueError,'wrong winner'):
                    certify(o,m,worst)

    def test_original_binary64(self):
        q=lambda pair:Fraction(*map(int,pair))
        restored=read(BASE/'gains.json')
        self.assertEqual([t['g']for t in restored],[50,78])
        for r in restored:
            base=list(map(float.fromhex,r['base']))
            coefficients=list(map(q,r['factors']))
            j,values,steps=decode_one(base,coefficients,q(r['D3']['product']))
            self.assertEqual((j,steps),(r['changed_user'],r['steps']))
            self.assertEqual([x.hex()for x in values],r['original'])
            self.assertEqual(len(r['tests']),12)
            for v in r['tests']:
                i,m=v['ordinal'],v['mode']
                self.assertEqual(self.rows[i]['python'][m]['model_sha256'],v['model'])
                self.assertEqual(values,raw(i)['python'][1])
            with self.assertRaises(ValueError):
                decode_one(values,coefficients,q(r['D3']['product']))

    def test_cannot_replace_a_winner(self):
        r=copy.deepcopy(self.rows[649])
        r['python']['MRT']['winner'][1]=r['python']['MRT']['winner'][0]
        with self.assertRaisesRegex(ValueError,'index'):
            check_case(r,649)
        r=copy.deepcopy(self.rows[3])
        r['python']['ZF']['product_sha256']='0'*64
        with self.assertRaisesRegex(ValueError,'exact product'):
            rerun(3,r,raw(3))

    def test_two_orders(self):
        t=read(BASE/'ordered.json')['comparison']
        self.assertTrue(t['ZF']['same_set'])
        self.assertFalse(t['MRT']['same_set'])
        self.assertGreater(t['ZF']['difference'],0)
        self.assertGreater(t['MRT']['difference'],0)


if __name__ == '__main__':
    unittest.main()
