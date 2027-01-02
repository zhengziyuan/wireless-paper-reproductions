"""Small offline checks for continuous restarts and the public numerical tables."""
import json
import unittest
import numpy as np
from restart_design import (HERE, FULL, SOURCE, ENDPOINTS, RANKED, BANK, MODES, SIZES,
    LAYOUTS, CAP, PRIMAL, DUAL, TIE, bounds, geometry, dense_points, load, order,
    read_design, prefix, picks, seeds, coarse_bank, orbit, draw_bank, objectives)
from restart_rates import test_rank as rank_score, evaluate, verify, FRESH
from restart_report import report
from restart_plot import draw


class RestartChecks(unittest.TestCase):
    def test_banks(self):
        for n in SIZES:
            box,center = bounds(n)
            g = 11
            x,last = draw_bank(n,g)
            self.assertTrue(BANK<=last<=4096)
            self.assertEqual(x.shape,(256,n,2))
            self.assertTrue((abs(x-center)<=box+1.e-12).all())
            i,j = np.triu_indices(n,1)
            self.assertGreaterEqual(np.linalg.norm(x[:,i]-x[:,j],axis=2).min(),.5-1.e-12)
            self.assertFalse(np.array_equal(x,draw_bank(n,g+1)[0]))
            np.testing.assert_array_equal(x,draw_bank(n,g)[0])
            indices,points,groups = coarse_bank(n)
            self.assertEqual(len(indices),1820 if n==4 else 8008)
            self.assertEqual(len(np.unique(groups)),load(FULL/f"sets-{n}-04.json")["shapes"])
            for row in indices[::137]:
                self.assertEqual(orbit(row),orbit(15-row[::-1]))

    def test_shortlist(self):
        U,B = geometry()
        for n in SIZES:
            high = dense_points(n)
            low = load(FULL/f"sets-{n}-04.json")
            for mode in MODES:
                rows = read_design(n,mode)
                for g in (0,17,49):
                    u,b = U[g,:n-1],B[g,:n-1]
                    _,q = seeds(n,g,mode,u,b,high)
                    self.assertEqual(q,rows[g]["source"])
                    self.assertEqual(q["coarse"][0],low["rows"][g]["python"][mode]["chosen"])
                    self.assertEqual(len({orbit(np.array(v)) for v in q["coarse"]}),4)

    def test_decisions(self):
        U,B = geometry()
        checked = 0
        for n in SIZES:
            high = dense_points(n)
            for mode in MODES:
                rows = read_design(n,mode)
                prior = load(SOURCE/"grid"/f"n{n}.json")[mode]
                for g,r in enumerate(rows):
                    x = r["items"]
                    picked = picks(x)
                    self.assertEqual(picked,r["selection"])
                    w = x[picked["mixed"]]["stat"]
                    self.assertGreaterEqual(w+TIE,max(x[k]["stat"] for k in RANKED))
                    self.assertGreaterEqual(x["polish"]["stat"],x["grid"]["stat"]-1.e-9)
                    np.testing.assert_allclose(x[picked["base"]]["position"],
                        prior["continuous"][g],rtol=0,atol=1.e-8)
                    self.assertEqual(r["source"]["grid"],high["rows"][g]["python"][mode]["chosen"])
                    points = np.array([x[k]["position"] for k in ENDPOINTS])
                    actual = objectives(points[None],U[g:g+1,:n-1],B[g:g+1,:n-1],mode)
                    np.testing.assert_allclose(actual[0],[x[k]["stat"] for k in ENDPOINTS],
                                               rtol=0,atol=1.e-8)
                    for j,k in enumerate(ENDPOINTS):
                        self.assertEqual(order(points[j]),x[k]["order"])
                        checked += 1
        self.assertEqual(checked,3200)

    def test_solver_logs(self):
        for n in SIZES:
            for mode in MODES:
                rows = read_design(n,mode)
                for g,r in enumerate(rows):
                    for k,x in r["items"].items():
                        c,t = x["audit"],x["trials"]
                        self.assertGreaterEqual(c["slack"],-PRIMAL)
                        self.assertTrue(all(mu>=0. for mu in c["multipliers"]))
                        self.assertEqual(x["steps"]>=CAP,x["limit"])
                        self.assertGreaterEqual(x["stat"],x["initial"]-1.e-10)
                        if k=="grid":
                            self.assertEqual(x["calls"],0)
                            self.assertFalse(x["passed"])
                        else:
                            self.assertGreater(x["calls"],0)
                        passed = (x["status"]==0 and not x["limit"] and x["kept"] and
                                  c["nnls"] and max(c["station"],c["complement"])<=DUAL)
                        self.assertEqual(x["passed"],passed)
                        if not x["kept"]:
                            self.assertIn("rejected",x)
                        if g==0:
                            y,s = np.array(t["history"]).T
                            self.assertEqual(len(s),1+t["callbacks"])
                            self.assertEqual(np.count_nonzero(np.diff(y)<-1.e-9),t["decreases"])
                            self.assertEqual(np.count_nonzero(s < -PRIMAL),t["infeasible"])
                            self.assertEqual(np.count_nonzero(np.diff(y[s>=-PRIMAL])<-1.e-9),
                                             t["feasible_decreases"])

    def test_rates(self):
        for n in SIZES:
            for mode in MODES:
                verify(evaluate(n,mode,layouts=[0,17,49]))

    def test_standalone(self):
        from practical import PRACTICAL, choose, run
        from restart_design import METHODS
        U,B = geometry()
        n = 4
        for method in PRACTICAL:
            u,b = U[17,:n-1],B[17,:n-1]
            terminal,result = choose(n,"MRT",u,b,17,method)
            self.assertEqual(tuple(result["attempts"]),METHODS[method])
            self.assertGreaterEqual(terminal["stat"],result["attempts"][result["base"]]["stat"])
            p = np.array(terminal["position"])
            expected = objectives(p[None,None],u[None],b[None],"MRT")[0,0]
            self.assertLess(abs(expected-terminal["stat"]),1.e-8)
        rows = run(6,"ZF","mixed",[0,17])
        for row in rows:
            self.assertEqual(row["starts"],10)
            self.assertGreaterEqual(row["stat"],row["base_stat"]-1.e-10)
            self.assertGreater(row["raw_fresh"],0.)
            self.assertGreater(row["sorted_original"],0.)

    def test_cross_fit(self):
        # Split halves disagree. The empirical best on either half should
        # incur a loss when it is carried unchanged to the other half.
        scores = np.arange(len(ENDPOINTS),0.,-1)
        x = np.repeat(scores[:,None],FRESH+10,axis=1)
        certain = rank_score(scores,x,0)
        self.assertEqual(certain["fresh_agree"],45)
        self.assertEqual(certain["test_gain"],0.)
        x[1,10:510] = scores[0]+1.
        x[1,510:] = scores[0]-3.
        shifted = rank_score(scores,x,0)
        self.assertEqual(shifted["fit_gain"],.5)
        self.assertEqual(shifted["test_gain"],-1.5)

    def test_matlab(self):
        x = load(HERE/"native.json")
        self.assertEqual(x["checked"],3200)
        self.assertEqual(x["evaluated"],6464000)
        self.assertEqual(x["witnessed"],1010000)
        self.assertEqual(x["ranks"],400)
        for panel in x["panels"]:
            light = panel["portable"]
            self.assertEqual(light["draws"],10)
            for mode in MODES:
                self.assertEqual(light[mode]["evaluated"],16000)
                self.assertEqual(light[mode]["certified"],panel[mode]["certified"])
                self.assertLess(light[mode]["max_rate"],1.e-7)
        self.assertLess(x["max_probe"],1.e-5)
        for k in ("max_rate","max_power","max_leak","max_stat","max_pair","max_certificate"):
            self.assertLess(x[k],1.e-7)

    def test_tables_and_figures(self):
        files,summary = report()
        self.assertEqual(summary,load(HERE/"summary.json"))
        for name,data in files.items():
            self.assertEqual(data.encode(),(HERE/(name+".csv")).read_bytes())
        for name,data in draw(files).items():
            self.assertEqual(data.encode(),(HERE/(name+".svg")).read_bytes())


if __name__=="__main__":
    unittest.main()
