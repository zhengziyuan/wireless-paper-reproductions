"""Positive and negative controls for the estimated-geometry designs."""
from pathlib import Path
import json
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from users import HERE, cases, describe, summarize, match, inputs, design_scene, replay, unpack, FIELDS
from estimate import estimate, received
from physics import generated, fixed_positions, mobile, channel, scenario
from coordinates import mrt,zf
from block_moves import stats_mrt, stats_zf


class Users(unittest.TestCase):
    def test_complete(self):
        tables={n:cases(n)for n in (4,6)}
        summary=summarize(HERE.parent,tables,json.loads((HERE/'vectors.json').read_bytes()))
        match(summary,json.loads((HERE/'users.json').read_bytes()))
        self.assertEqual(sum(t['draws_per_language'] for t in summary['arrays']),20400000)
        self.assertFalse(summary['paper_pass'])

    def test_replay(self):
        for n in (4,6):
            table=cases(n)
            for g in (0,7,83):
                err,_=replay(n,g,[1,4,21,49,50],table)
                self.assertLess(err,1e-8)

    def test_positions(self):
        for n in (4,6):
            d,t,p,z,rng=generated(n,n-1,3)
            x=d[:,None]*np.c_[np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)]
            delta=rng.uniform(-1,1,x.shape)
            for k in (0,1,17,28,50):
                u=estimate(n,3,k)
                a=np.array(u['elevation'])
                b=np.array(u['azimuth'])
                y=np.array(u['distances_m'])[:,None]*np.c_[np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)]
                np.testing.assert_allclose(y-x,(k/50)*delta,atol=1e-10,rtol=0)

    def test_tangent(self):
        for n in (4,6):
            poses=inputs(n,[(2,12),(5,27)])
            scenes=[design_scene(t) for t in poses]
            d,g=[np.stack([s[i] for s in scenes]) for i in (0,1)]
            x=np.stack([fixed_positions(n)]*len(d))
            for k in (0,n-1):
                for generator,audit in ((stats_mrt,mrt),(stats_zf,zf)):
                    f,grad,rho,a=generator(x,k,d,g)
                    for j,scene in enumerate(scenes):
                        delta=np.array([[1e-5,-2e-5]])
                        v,dv,tangent=audit(x[j:j+1],np.array([k]),delta,scene,1.)
                        self.assertAlmostEqual(v[0],f[j],places=8)
                        if a is None:
                            test=grad[j]-rho[j]*delta[0]
                        else:
                            shift=((grad[j]-.5*rho[j,:,None]*delta)*delta).sum(axis=1)
                            test=((grad[j]-rho[j,:,None]*delta)/(a[j]+shift)[:,None]).sum(axis=0)/np.log(2.)
                        np.testing.assert_allclose(tangent[0],test,atol=1e-8,rtol=1e-8)

    def test_true_channel(self):
        for n in (4,6):
            scene=scenario(n,n-1,5,100.)
            t=fixed_positions(n)
            for m in ('MRT','ZF'):
                r,p,l=received(n,5,t,m)
                y,_,_=mobile(channel(t,scene),1.,m)
                self.assertLess(abs(r-y).max(),1e-8)

    def test_discrepancies(self):
        q=json.loads((HERE/'user-gaps.json').read_bytes())
        groups={n:cases(n) for n in (4,6)}
        expected={(n,r[0]//50,1+r[0]%50,m) for n,rows in groups.items()
                  for r in rows for j,m in enumerate(('MRT','ZF')) if r[5][j]>=1e-6}
        seen=set()
        for entry in q['rows']:
            key=tuple(entry[k] for k in ('N','g','level','mode'))
            n,g,k,m=key
            self.assertNotIn(key,seen)
            seen.add(key)
            sc=scenario(n,n-1,g,100.)
            row=groups[n][50*g+k-1]
            j=int(m=='ZF')
            for idx in (0,1):
                expected_x=unpack(row[1+j+2*idx],n)['terminal']
                np.testing.assert_array_equal(expected_x,entry['positions'][idx])
            y=np.stack([mobile(channel(np.asarray(x),sc),1.,m)[0] for x in entry['positions']])
            d=abs(y[0]-y[1])
            self.assertLess(entry['maximum_same_position'],1.e-8)
            self.assertAlmostEqual(d.max(),entry['between'],delta=1.e-8)
            self.assertLessEqual(d.max(),row[5][j]+1e-8)
            np.testing.assert_allclose(y.mean(axis=1),entry['means'],atol=1e-8,rtol=0)
            self.assertEqual(entry['count'],len(entry['indices']))
            self.assertTrue(set(np.nonzero(d>1.01e-6)[0])<=set(entry['indices'])<=set(np.nonzero(d>.99e-6)[0]))
        self.assertEqual(expected,seen)

    def test_active_corner(self):
        from block_moves import solve_row
        positions=np.array([[[0.,0.],[-1.,0.],[0.,-1.],[-1.,-1.]]])
        stats=(np.array([4.]),np.array([[2.,3.]]),np.ones(1),None)
        x,y,rare,gap,primal=solve_row(positions,0,np.ones(2),stats,vertices=True)
        np.testing.assert_allclose(x,[[1.,1.]])
        self.assertAlmostEqual(y[0],4.)
        self.assertFalse(rare[0])
        self.assertEqual(max(gap[0],primal[0]),0.)

    def test_missed_stop(self):
        t=cases(4)[0][1]
        t[FIELDS.index('last_increase')]=5e-5
        with self.assertRaisesRegex(ValueError,'sweep'):
            unpack(t,4)

    def test_bad_certificate(self):
        t=cases(6)[0][2]
        t[FIELDS.index('max_gap_ratio')]=1.01
        with self.assertRaisesRegex(ValueError,'independent'):
            unpack(t,6)


if __name__=='__main__':
    unittest.main()
