"""Dense statistical grid, continuous baselines and original-size receiver checks."""
from copy import deepcopy
import unittest
from pathlib import Path
import sys
import numpy as np
base=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(base),str(base/'models')]
from report_six import read,records,summarize,HERE,primitives,control,MODES
from draw_six import draw
from six import layout,rank,pack,unpack,Model


class Six(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=records()
        cls.baseline=read(HERE/'continuous.json')
        cls.source=read(base/'models/vectors.json')

    def test_summary(self):
        q=summarize(self.rows,self.baseline,self.source)
        self.assertEqual(q,read(HERE/'summary.json'))
        self.assertEqual(q['D'],[3,4])
        self.assertEqual(q['sets_per_mode_per_lane'],809200)
        self.assertEqual(draw(q,self.source),(HERE/'comparison.svg').read_text('utf8'))

    def test_checks(self):
        for i in (0,1,99,100,134,199):
            control(self.rows[i],primitives(i),True,True)
        for i in range(0,200,10):
            control(self.rows[i],primitives(i))

    def test_unscreened(self):
        for i in [0,30,72]:
            for z in primitives(i):
                model=unpack(z,3)
                result=rank(model,True)
                for m in MODES:
                    self.assertEqual(result[m]['finalists'],84)
                    saved=rank(model,chunk=14)
                    for field in ['indices','product','ties','total']:
                        self.assertEqual(result[m][field],saved[m][field])

    def test_bad_inputs(self):
        for k in ('ratio_sha256','indices'):
            row=deepcopy(self.rows[87])
            t=row['python']['MRT']
            if k=='ratio_sha256':t[k]='0'*64
            else:t[k]=[0]*6
            with self.assertRaises(ValueError):control(row,primitives(87))
        bad=deepcopy(self.baseline)
        bad[25]['matlab']['ZF']['first_stop']=False
        with self.assertRaises(ValueError):summarize(self.rows,bad,self.source)
        bad=pack(layout(4,34))
        bad[3][0][1]=1.e6
        with self.assertRaises(ValueError):unpack(bad,4)


if __name__=='__main__':unittest.main()
