"""Integrity tests for the conditional user and Rician sweeps."""
import json
import unittest
from copy import deepcopy
import numpy as np
from axis_report import HERE,recompute,validate,load,read
from axis_exchange import packet
from sources_axis import axis,series


class Axis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data,cls.mat,cls.states,cls.old,cls.refs=load()

    def test_sweeps(self):
        report=json.loads(json.dumps(recompute()))
        self.assertEqual(report,read(HERE/'results.json'))
        self.assertEqual(report['total'],145)
        self.assertEqual([t['count']for t in report['axes'].values()],[30,30,45,40])
        self.assertEqual(len(self.data),27)
        self.assertEqual(report['legends']['7a']['caption_db']['db'],10)
        self.assertEqual(report['legends']['7a']['file_db']['db'],20)
        self.assertEqual(report['legends']['7b']['caption_db']['db'],20)
        self.assertEqual(report['legends']['7b']['file_db']['db'],10)

    def test_unrecovered_input(self):
        points=self.data.copy()
        del points[6,0]
        with self.assertRaises(ValueError):
            validate(points,self.mat,self.states,self.old)

    def test_infeasible(self):
        report=recompute()
        counts={t['db']:t['infeasible']for t in report['axes']['8a']['points']}
        self.assertEqual([counts[i]for i in (0,3,6)],[101,63,13])
        self.assertLess(report['comparable'],report['total'])
        for panel in report['axes'].values():
            for row in panel['points']:
                for v in row['methods'].values():
                    self.assertEqual(v['ceiling'] is None,bool(row['infeasible']))
                    self.assertEqual(v['outside'] is None,bool(row['infeasible']))
        q=deepcopy(self.data[6,0])
        i=q['infeasible'][0]
        self.assertGreater(q['protected'][i][0],100.000011)
        self.assertIsNone(q['limits'][i])
        q['limits'][i]=[0,0,0]
        with self.assertRaises(ValueError):
            validate({**self.data,(6,0):q},self.mat,self.states,self.old)

    def test_no_selective_mean(self):
        q=deepcopy(self.data[6,6])
        q['means']=q['subset']
        with self.assertRaises(ValueError):
            validate({**self.data,(6,6):q},self.mat,self.states,self.old)

    def test_changed_power(self):
        q=deepcopy(self.data[6,0])
        i=q['infeasible'][0]
        q['protected'][i]=[95,105]
        with self.assertRaises(ValueError):
            validate({**self.data,(6,0):q},self.mat,self.states,self.old)

    def test_clip(self):
        mt=deepcopy(self.mat)
        mt[6]['slices'][0]['peak'][0][0]=.001
        with self.assertRaises(ValueError):
            validate(self.data,mt,self.states,self.old)

    def test_ends(self):
        self.assertIn(24,series(6))
        self.assertNotIn(24,series(1))
        with self.assertRaises(ValueError):
            axis(read(HERE.parent/'configuration.json'),1,24)

    def test_inputs(self):
        cfg=read(HERE.parent/'configuration.json')
        for u in range(1,7):
            z=packet(cfg,u,self.states[u],{d:v for (r,d),v in self.data.items()if r==u},0,2)
            self.assertEqual(z['zd'].shape,(2,u,16))
            self.assertEqual(z['zg'].shape,(2,16-u,16))
            self.assertEqual(z['zl'].shape,(2,25,16))
            self.assertEqual(z['zr'].shape,(2,u,25))
            np.testing.assert_allclose(abs(z['phi']),1,rtol=0,atol=1e-12)


if __name__=='__main__':
    unittest.main()
