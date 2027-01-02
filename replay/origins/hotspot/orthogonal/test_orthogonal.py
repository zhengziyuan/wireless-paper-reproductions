"""Fast checks of metric geometry, pairing and statistical selection."""
import copy
import unittest
import numpy as np

from metrics_null import complement, svd_complement, old_square, catalogue, adj
from run_orthogonal import shared, record, angular_test, unpack, HERE
from orthogonal_report import combined, statistics, verify_case
from phase_design import penalty


class Checks(unittest.TestCase):
    def test_orthonormal_rows(self):
        h = np.eye(16,dtype=complex)[:12]
        np.testing.assert_allclose(old_square(h)[0],complement(h))
        np.testing.assert_allclose(complement(h),svd_complement(h))

    def test_nonorthogonal_rows(self):
        h = np.zeros((3,16),complex)
        h[:,0] = 1.
        h[1,1] = .1j
        h[2,2] = -.1
        q = complement(h)
        old,sum_proj = old_square(h)
        np.testing.assert_allclose(old,penalty(h[None],3)[0])
        np.testing.assert_allclose(q,svd_complement(h),atol=1e-12)
        np.testing.assert_allclose(q@q,q,atol=1e-12)
        np.testing.assert_allclose(h@q,0.,atol=1e-12)
        lam,v = np.linalg.eigh(sum_proj)
        vec = v[:,-1]
        self.assertGreater(lam[-1],2.)
        self.assertAlmostEqual(np.vdot(vec,old@vec).real,(1.-lam[-1])**2)
        self.assertLess(np.linalg.norm(q@vec),1e-10)

    def test_rank_guard(self):
        with self.assertRaises(ValueError):
            complement(np.ones((3,16)))

    def test_selection_is_statistical(self):
        case,states = combined(0)
        winner = statistics(states)
        manipulated = copy.deepcopy(states)
        for label,z in manipulated.items():
            z["mc"] = dict(mean=-999 if label==winner else 999)
        self.assertEqual(winner,statistics(manipulated))
        verify_case(0,case,states,shared.inputs()[0])

    def test_training_replay(self):
        _,db,u,gate = shared.inputs()[17]
        z = shared.model(shared.config(db,u))
        T,meta = catalogue(z,gate,db,u)
        data = record(17)
        for name,V in T.items():
            np.testing.assert_allclose(V,unpack(data["metrics"][name]),atol=1e-9,rtol=0.)
        self.assertEqual(meta["training"]["amplified"],data["diagnostics"]["training"]["amplified"])
        self.assertLess(max(angular_test(z,T)["derivative"].values()),1e-7)

    def test_new_single_start(self):
        case = record(0)
        _,db,u,gate = shared.inputs()[0]
        z = shared.model(shared.config(db,u))
        T = unpack(case["metrics"]["orthogonal"])
        trial,_,_,_ = shared.one(z,T,gate,"TwoStage",0)
        ref = case["designs"]["orthogonal"]["trials"][0]
        self.assertAlmostEqual(ref["score"],trial["score"],places=6)
        self.assertLess(trial["power_error"],1e-7)
        self.assertGreaterEqual(trial["protection_margin"],-1e-8)

    def test_paired_tables(self):
        from orthogonal_report import reports, verify_tables
        data,summary = reports()
        self.assertEqual(summary["designs"],76)
        self.assertEqual(summary["holdout_checks"],76000)
        verify_tables(data)

    def test_chart_replay(self):
        from orthogonal_plot import draw
        for name,text in draw().items():
            self.assertEqual(text.encode(),(HERE/f"{name}.svg").read_bytes())


if __name__=="__main__":
    unittest.main()
