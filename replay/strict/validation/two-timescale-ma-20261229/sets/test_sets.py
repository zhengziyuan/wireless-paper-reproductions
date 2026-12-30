"""Independent orbit counts, finite products, draw-level checks and failure controls."""
from copy import deepcopy
import unittest
from pathlib import Path
import numpy as np
from grid_data import replay,replay_case,folder,read,HERE,waveforms,validate,MODES,LANES,LAST
from visual import draw
from orbits import translated,aperture,prepare
from models import compact,recover,encode,fresh
from itertools import combinations


class Comparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sets={n:replay(n)for n in (4,6) if (folder(n)/'summary.json').is_file()}
        if not cls.sets:raise ValueError('missing summary')

    def test_shape_partition(self):
        for n,d in ((4,3),(6,3),(4,5),(6,4)):
            seen=set()
            for q in combinations(range(d*d),n):
                if q[0]>=d or min(i%d for i in q)>0:continue
                m=q[-1]//d*d+max(i%d for i in q)
                if q>tuple(m-i for i in reversed(q)):continue
                for v in translated(q,d):
                    self.assertNotIn(v,seen)
                    seen.add(v)
            self.assertEqual(seen,set(combinations(range(d*d),n)))

    def test_spacing(self):
        for n,d in ((4,8),(6,8)):
            raw=fresh(n,d,0)
            t=prepare(raw,n,d)
            self.assertEqual(t[1],446421 if n==4 else 47864208)
        with self.assertRaises(ValueError):
            aperture((0.,.5,1.1),(0.,.45,1.),4)

    def test_anchors(self):
        for n in self.sets:
            for d in [5,LAST[n]]:
                model=fresh(n,d,23)
                pack=compact(model)
                self.assertEqual(encode(model),encode(recover(pack,n,d)))
                pack[-1][1]=int(pack[-1][1])+1
                self.assertNotEqual(encode(model),encode(recover(pack,n,d)))

    def test_plots(self):
        refs=read(HERE.parent/'models/vectors.json')
        for n,(rows,q)in self.sets.items():
            self.assertEqual(draw(q,refs),(folder(n)/'comparison.svg').read_text('utf8'))
            self.assertEqual(len(rows),len(q['axes'])*100)
            self.assertEqual(len(rows)*2000,q['draws_per_lane'])

    def test_individual_draws(self):
        for n,(rows,q)in self.sets.items():
            positions={0,100,199,200,207,208,299,len(rows)-1}
            positions.update(range(300,len(rows),100))
            for i in sorted(positions):
                if i>=len(rows):continue
                t=rows[i]
                raw=waveforms(n,i,t)
                replay_case(t,raw)

    def test_invalid(self):
        for n,(rows,q)in self.sets.items():
            i=len(rows)-1
            t=deepcopy(rows[i])
            models=waveforms(n,i,t)
            t['matlab']['ZF']['product_sha256']='0'*64
            with self.assertRaises(ValueError):replay_case(t,models)
            t=deepcopy(rows[i])
            t['python']['MRT']['indices'][1]=t['python']['MRT']['indices'][0]
            with self.assertRaises(ValueError):validate(n,i,t)
            t=deepcopy(rows[i])
            t['changes']['ZF'][1]=-1.
            with self.assertRaises(ValueError):validate(n,i,t)
            t=deepcopy(rows[i])
            t['digests']['matlab']='0'*64
            with self.assertRaises(ValueError):waveforms(n,i,t)
            a=deepcopy(models[1])
            a[-1][0,0]*=1j
            with self.assertRaises(ValueError):prepare(a,n,t['D'])


if __name__=='__main__':unittest.main()

