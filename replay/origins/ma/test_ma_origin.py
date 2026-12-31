"""Short offline regression checks, no full bank optimization."""
from __future__ import annotations

import copy
import json
import unittest
import xml.etree.ElementTree as ET

import numpy as np

from channels import HERE, require, load_bank, validate, population, channel, lattice
from plan import plan, axes
from archive import score, historical
from recheck import validate_terminal, read_key, scalar_rates
from accelerate import Criterion, Geometry, refine, DUAL
from correlation import transform
from qtransform import legacy_mrt
from quad_beam import full_qt
from fast_fixed import suite
from power_challenge import data, terms, compete
from sensitivity import moved_users, displacement, violations
from check_positions import offset
from measurement import read_rows
from findings import build
from curvature import mrt_hessian, differences
from quality import check_second_order
from tables import summarize
from plots import render
from curves import verify
from retain_fixed import audit as check_retained


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bank = load_bank()

    def test_source_fields(self):
        bank = copy.deepcopy(self.bank)
        bank["xy"][3][1][0] += 1e-5
        with self.assertRaises(ValueError):
            validate(bank)
        with self.assertRaises(ValueError):
            population(self.bank,6,5,[50])
        with self.assertRaises(ValueError):
            population(self.bank,6,5,[2,2])
        u, b, z = population(self.bank,6,5,[0,2])
        u2, b2, z2 = population(self.bank,4,3,[0,2])
        np.testing.assert_array_equal(u[:, :3],u2)
        np.testing.assert_array_equal(z[:, :, :4, :3],z2)
        np.testing.assert_array_equal(b[:, :3],b2)
        self.assertFalse(np.array_equal(z,population(self.bank,6,5,[0,2],fresh=10)[2]))

    def test_figure_identity(self):
        for f in range(3,17):
            for index in axes(f).values():
                for x, code in index:
                    self.assertIn(code,plan())
        self.assertEqual(dict(axes(7)[6])[20],dict(axes(5)[6])[30])
        self.assertEqual(dict(axes(11)[6])[5],dict(axes(5)[6])[30])

    def test_historical_update(self):
        u,b,z = population(self.bank,6,5,[0,1])
        state = historical("ZF",6,u,b,.01)
        stored = read_key("k-6-0")["ZF"]
        np.testing.assert_allclose(state["t"], stored["positions"][:2],atol=1e-8,rtol=0)
        self.assertEqual(state["s"].tolist(), stored["first"][:2])

    def test_first_order(self):
        u,b,z = population(self.bank,6,5,[0])
        t = lattice(6,1.5)
        for mode in ("MRT","ZF"):
            f = Criterion(mode,6,u[0],b[0],100.,1.)
            g = f(t)[1]
            d = np.arange(12,dtype=float)/13
            eps = 1e-6
            fd = (f(t.ravel()+eps*d)[0] - f(t.ravel()-eps*d)[0])/(2*eps)
            self.assertAlmostEqual(g@d,fd,places=5)
            self.assertLess(abs(g.reshape(6,2).sum(axis=0)).max(),1e-9)
            geo = Geometry(6,[3.,2.])
            solution,log = refine(f,geo,t)
            self.assertGreaterEqual(f(solution)[0],f(t)[0]-1e-9)
            self.assertGreaterEqual(geo.slack(solution.ravel()).min(),-2e-9)
            self.assertLess(log["gradient"],DUAL*10)

    def test_nonnegative_power(self):
        record = read_key("p-100-30")
        fixed = record["fixed"]
        self.assertEqual(fixed["negative"],71)
        self.assertLess(np.mean(fixed["mean"]["ZF"]),np.mean(fixed["mean"]["relaxed_ZF"]))
        validate_terminal(record,self.bank,record["qt"])
        record["ZF"]["positions"][0][0][0] = 9.
        with self.assertRaises(ValueError):
            validate_terminal(record,self.bank)
        h = np.array([[[1.,0.],[0.,.1],[0.,0.],[0.,0.]]],complex)
        p = scalar_rates(h,1.)
        self.assertEqual(p["negative"],1)
        self.assertAlmostEqual(p["water"][0],1.,places=10)

    def test_conditional_law(self):
        # For two independent unit-variance modes, X follows Gamma(2,1).
        # E[1/X]=1, and integrating (1+t)^(-2) gives E[log(1+X)]=1.
        rate,inverse,rt,it = transform(np.ones((1,2)),np.zeros((1,2)),40)
        self.assertAlmostEqual(inverse[0],1.,places=10)
        self.assertAlmostEqual(rate[0],1/np.log(2.),places=10)
        self.assertLess(max(rt[0],it[0]),1e-14)
        with self.assertRaises(ValueError):
            transform(np.ones((1,1)),np.zeros((1,1)))

    def test_fixed_beams(self):
        u,b,z = population(self.bank,6,5,[0])
        h = channel(lattice(6,.5),u,b,z,100.)[0,:2]
        f,r,p,log = legacy_mrt(h,1.)
        self.assertGreaterEqual((r-f).min(),-1e-9)
        self.assertLessEqual(p.sum(axis=1).max(),1+1e-9)
        self.assertLessEqual(log["max_gap"],2e-8)
        w,f,r,log = full_qt(h,1.)
        self.assertGreaterEqual((r-f).min(),-1e-8)
        self.assertLessEqual(np.linalg.norm(w,axis=(1,2)).max(),1+1e-9)
        self.assertLessEqual(log["support"],2e-7)
        for scheme in ("mrt","full"):
            w,r,log = suite(h,1.,scheme)
            self.assertLess(log["error"],1e-8)
            self.assertLess(log["norm"],1e-8)

    def test_directional_power(self):
        # Dropping a useful orthogonal stream is stationary in amplitudes.
        # A power-direction test detects the missing stream.
        h = np.array([[[1.,0.],[0.,2.],[0.,0.]]], complex)
        old = h.copy()
        old[:,:,1] = 0
        v,c,d = data(h)
        x = np.array([[[1.,0.]]])
        rate,u,w = terms(c,d,x)
        f = ((u-w)/np.log(2.))[0,0]
        self.assertGreater(f[1],1.)
        dx = np.array([[[-1.,1.]]])
        eps = 1e-7
        fd = (terms(c,d,x+eps*dx)[0][0,0]-rate[0,0])/eps
        self.assertAlmostEqual(fd,f[1]-f[0],places=5)
        w,val,log = compete(h,old)
        p = np.sum(abs(w[0])**2,axis=0)
        np.testing.assert_allclose(p,[.125,.875],atol=1e-5)
        self.assertLessEqual(log["gap"],log["tolerance"])
        self.assertGreater(val[0],rate[0,0])

    def test_perturbed_projection(self):
        u,b,z = population(self.bank,4,3,range(50))
        unit,dx = displacement(4,50)
        a,d,field = moved_users(u,b,z,unit,.75)
        u0,b0 = offset(self.bank,4,unit,.75)
        np.testing.assert_allclose(a,u0,atol=1e-12,rtol=0)
        np.testing.assert_allclose(d,b0,atol=1e-9,rtol=1e-12)
        t = np.asarray(read_rows(HERE,4)[-1]["MRT"]["commands"])
        self.assertEqual(violations(t,[2.,2.])[0],0)

    def test_curvature(self):
        u,b,_ = population(self.bank,8,4,[0])
        fn = Criterion("MRT",8,u[0],b[0],100.,1.)
        x = lattice(8,2.).ravel()
        H = mrt_hessian(fn,x)
        np.testing.assert_allclose(H,H.T,rtol=1e-11,atol=1e-10)
        np.testing.assert_allclose(H,differences(fn,x),rtol=2e-6,atol=1e-6)
        q = check_second_order(HERE,self.bank)
        self.assertEqual(q["selected"],6)
        self.assertEqual(q["passed"],6)

    def test_numeric_summary(self):
        r = build()
        self.assertEqual(r["samples"]["points"],136)
        self.assertEqual(r["samples"]["fixed_points"],61)
        self.assertEqual(r["agreement"]["all"]["n"],200)
        self.assertEqual(r["raster"],json.loads((HERE/"findings.json").read_bytes())["raster"])

    def test_full_table(self):
        data,summary = summarize()
        for f,buf in data.items():
            self.assertEqual(buf.encode(),(HERE/"tables"/f"fig{f:02d}.csv").read_bytes())
        self.assertEqual(set(data),set(range(3,21)))
        self.assertEqual(summary,json.loads((HERE/"comparisons.json").read_bytes()))

    def test_primary_figures(self):
        expected = 4*600*3+2*9*5+2*11*5+2*18*2+2*12*4+4*3*600*3+4*2*51+6*(16+10)
        self.assertEqual(verify(HERE),expected)
        for path in sorted((HERE/"retained").glob("*.json")):
            data = json.loads(path.read_bytes())
            self.assertLess(check_retained(HERE,self.bank,data),1.e-7)
            for mode in ("MRT","OPT"):
                self.assertTrue(all(v["mean"]>=-1.e-8 for v in data[mode]["gain"].values()))

    def test_chart_replay(self):
        for tag,svg in render().items():
            self.assertEqual((HERE/"plots"/(tag+".svg")).read_bytes(),svg.encode())
            root = ET.fromstring(svg)
            self.assertTrue(root.tag.endswith("svg"))
            self.assertNotIn("script",svg.lower())


if __name__ == "__main__":
    unittest.main()
