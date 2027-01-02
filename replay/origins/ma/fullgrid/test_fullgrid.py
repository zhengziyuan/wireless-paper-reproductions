"""Offline MA grid tests. No compiled library or MATLAB installation required."""
from math import comb
import unittest
import numpy as np
from fullgrid_search import (HERE, LAYOUTS, MODES, TIE, case_file,
                             divisions, direct_replay, spacings)
from fullgrid_rates import read
from fullgrid_report import rate_record, values, report
from channels import load_bank, population
from grids import exact, sites
from archive import score


class GridChecks(unittest.TestCase):
    def test_separation(self):
        for n in (4,6):
            for d in divisions(n):
                t = sites(n,d)
                r = np.linalg.norm(t[:,None]-t[None],axis=-1)
                np.testing.assert_array_equal(r>=.5-1.e-12,spacings(n,d))
                if d<=4:
                    self.assertEqual(read(case_file(n,d))["total"],comb(d*d,n))

    def test_all_placements(self):
        count = 0
        for n in (4,6):
            i,j = np.triu_indices(n,1)
            for d in divisions(n):
                valid = spacings(n,d)
                data = read(case_file(n,d))
                self.assertEqual(data["layouts"],LAYOUTS)
                for g,r in enumerate(data["rows"]):
                    self.assertEqual((r["n"],r["d"],r["layout"]),(n,d,g))
                    self.assertTrue(0<r["shapes"]<=r["total"]==data["total"])
                    for label in ("python","matlab"):
                        self.assertLess(r[label]["phase_error"],1.e-11)
                        for mode in MODES:
                            result = r[label][mode]
                            self.assertTrue(1<=result["exact_ties"]<=result["near_ties"]<=result["finalists"])
                            self.assertLessEqual(result["cost"],TIE)
                            self.assertLess(result["product_error"],1.e-6)
                            self.assertEqual(len(result["product"]),64)
                            for key in ("chosen","strict"):
                                idx = np.array(result[key])
                                self.assertTrue(np.all(np.diff(idx)>0))
                                self.assertTrue(np.all(valid[idx[i],idx[j]]))
                            count += 1
        self.assertEqual(count,5200)

    def test_exact_shortlists(self):
        for n in (4,6):
            for d in (3,max(divisions(n))):
                page = read(case_file(n,d))
                for j in (0,49):
                    direct_replay(page["rows"][j])

    def test_direct_coarse_search(self):
        bank = load_bank()
        for n in (4,6):
            u,b,_ = population(bank,n,n-1,[0])
            for d in (3,4):
                row = read(case_file(n,d))["rows"][0]
                for k in MODES:
                    ids,q = exact(n,d,u,b,k)
                    self.assertEqual(q["tested"],row["total"])
                    np.testing.assert_array_equal(ids[0],row["python"][k]["chosen"])

    def test_fresh_draws(self):
        for n in (4,6):
            bank = load_bank()
            u,b,z = population(bank,n,n-1,[17],fresh=1000)
            for d in (3,max(divisions(n))):
                page = read(case_file(n,d))["rows"][17]["python"]
                rates = rate_record(n,d)
                for k in MODES:
                    t = sites(n,d)[page[k]["chosen"]][None]
                    y,err,leak = score(t,u,b,z,100.,1.,k)
                    self.assertLess(err,1.e-9)
                    self.assertLess(leak,1.e-12)
                    self.assertAlmostEqual(float(y.mean()),values(rates,k,"grid")[2,17],places=8)

    def test_native(self):
        native = read(HERE/"native.json")
        self.assertEqual(len(native["points"]),28)
        self.assertEqual(native["exact"],2600)
        self.assertEqual(native["matched"],3434000)
        self.assertEqual(native["evaluated"],3838000)
        self.assertLess(native["max_power"],1.e-8)
        self.assertLess(native["max_rate"],1.e-7)
        self.assertLess(native["max_stat"],1.e-8)
        self.assertLess(native["max_leak"],1.e-7)
        for r in native["points"]:
            n,d = r["n"],r["d"]
            if d:
                page = read(case_file(n,d))
                count = sum(t["matlab"][k]["finalists"] for t in page["rows"] for k in MODES)
                self.assertEqual(count,r["ratios"])

    def test_portable(self):
        native = read(HERE/"native.json")
        covered = []
        for r in native["portable"]:
            n = r["n"]
            self.assertEqual(r["modes"],list(MODES))
            self.assertEqual((r["layouts"],r["draws"]),(50,10))
            self.assertEqual(r["placements"],100*len(r["points"]))
            self.assertEqual(r["matched"],10*r["placements"])
            self.assertLess(max(r["max_power"],r["max_stat"]),1.e-8)
            self.assertLess(max(r["max_rate"],r["max_leak"]),1.e-7)
            changes = 0
            for j,d in enumerate(r["points"]):
                covered.append((n,d))
                page = rate_record(n,d)
                for k,mode in enumerate(MODES):
                    changes += page[mode]["tie_changes"]
                    y,x,_ = values(page,mode,"grid")
                    self.assertLess(abs(float(y.mean())-r["stat"][j][k]),1.e-8)
                    self.assertLess(abs(float(x.mean())-r["original"][j][k]),1.e-7)
                    se = float(x.std(ddof=1)/np.sqrt(LAYOUTS))
                    self.assertLess(abs(se-r["original_se"][j][k]),1.e-7)
            self.assertEqual(changes,r["deployment_changes"])
        self.assertEqual(sorted(covered),[(n,d) for n in (4,6) for d in divisions(n)])

    def test_tables(self):
        files,summary = report()
        for k,v in files.items():
            self.assertEqual((HERE/(k+".csv")).read_bytes(),v.encode())
        for n in (4,6):
            z = summary["fig"+str(17+n//2)]
            self.assertEqual(z["layouts"],50)
            for mode in MODES:
                entry = z[mode]
                self.assertEqual(entry["placements"],50*len(divisions(n)))
                self.assertEqual(sum(entry[k] for k in ("same","translated","inverted","other")),
                                 entry["placements"])


if __name__=="__main__":
    unittest.main()
