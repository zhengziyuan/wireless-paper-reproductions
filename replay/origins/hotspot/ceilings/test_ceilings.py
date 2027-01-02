"""Short synthetic tests plus real-channel smoke checks, with no optimization restart."""
import unittest
import json
import csv
import numpy as np
from price_limit import H, fixed_tangent, LOG2
from phase_limit import diagonal_bound, partition, multi_phase, coefficients, lift, coupled_limit
from rebuild_ceilings import recompute, compare, source, read_table, HERE


def circular(rng, shape):
    return (rng.standard_normal(shape)+1j*rng.standard_normal(shape))/np.sqrt(2.)


class CertificateTests(unittest.TestCase):
    def test_rank_one(self):
        rng = np.random.default_rng(1921)
        a = circular(rng,(7,26,1))
        d,_ = diagonal_bound(a@H(a),4)
        exact = np.sum(abs(a[:,:,0]),axis=1)**2
        np.testing.assert_allclose(d.sum(axis=1),exact,rtol=1.e-8)

    def test_penalty_minorant(self):
        rng = np.random.default_rng(1925)
        v = rng.uniform(.1,5.,(50,15))
        tau = rng.uniform(.01,.7,v.shape)
        rho = rng.uniform(.05,.999,50)
        c = rng.uniform(.1,100.,50)
        touch = rng.uniform(0.,1.,v.shape)
        rate,intercept = coefficients(v,tau,rho,c,touch)

        def original(x):
            term = rho[:,None]*x
            extra = v/(1.-tau)*term/(1.-term)
            loss = tau*term*x/(1.-tau+tau*term)
            return extra.sum(axis=1)+c*loss.sum(axis=1)

        def line(x):
            return np.sum(x*rate,axis=1)-intercept

        np.testing.assert_allclose(line(touch),original(touch),atol=1.e-9)
        for i in range(50):
            x = rng.uniform(0.,1.,v.shape)
            self.assertTrue(np.all(line(x)<=original(x)+1.e-10))

    def test_coupled_price_bound(self):
        # Protected channels have overlapping directions. The last feed
        # is outside their support and provides a feasible hotspot uplink.
        rng = np.random.default_rng(1927)
        Y = np.zeros((16,15),complex)
        Y[:15] = (.77*np.eye(15)+.055*np.roll(np.eye(15),1,axis=0))
        M = Y.conj().T@Y
        self.assertTrue(np.all(np.linalg.eigvalsh(M)<1.))
        self.assertTrue(np.all(np.diag(M).real<.66))
        nu = np.ones((1,15))
        p = 2.*nu
        Z = .015*circular(rng,(1,26,16))
        Z[:,:,15] = 1.
        hmax = diagonal_bound(Z@H(Z),16)[0].sum(axis=1)
        b = np.array([85.])
        split = np.array([1.])
        bound,cert,_ = coupled_limit(Z,Y.conj().T[None],nu,b,split,hmax,p)
        self.assertGreater(cert["quadratic"][0],0.)
        J0 = np.eye(16)+Y@Y.conj().T
        # The extra protected powers sum to 15, leaving 70 for the hot row.
        for _ in range(8):
            x = np.exp(1j*rng.uniform(-.3,.3,26))
            h = x.conj()@Z[0]
            J = J0+70.*np.outer(h.conj(),h)
            frac = np.diag(2.*Y.conj().T@np.linalg.solve(J,Y)).real
            self.assertTrue(np.all(frac>2./3.))
            beta = 70.*(h@np.linalg.solve(J0,h.conj())).real
            self.assertGreater(beta,split[0])
            self.assertLess(beta,bound[0])

    def test_indefinite_surface_form(self):
        rng = np.random.default_rng(1926)
        base = circular(rng,(4,26,26))
        Q = base+H(base)
        F,sigma = lift(Q)
        shifted,_ = diagonal_bound(F,10)
        delta = shifted-sigma[:,None]
        self.assertTrue(np.all(np.linalg.eigvalsh(np.eye(26)*delta[:,:,None]-Q)>0.))
        for i in range(20):
            x = np.exp(2j*np.pi*rng.uniform(size=(4,26)))
            value = np.einsum('ni,nij,nj->n',x.conj(),Q,x).real
            self.assertTrue(np.all(value<=delta.sum(axis=1)))

    def test_affine_envelope(self):
        rng = np.random.default_rng(1922)
        a = 10.**rng.uniform(-6.,7.,size=(14,5))
        y,slope = partition(a)
        self.assertTrue(np.all(slope>0.))
        draws = rng.dirichlet(np.ones(5),size=(14,1200))
        test = np.log1p(a[:,None,:]*draws**2).sum(axis=2)
        self.assertTrue(np.all(test.max(axis=1)<=y+1.e-11))

    def test_log_determinant(self):
        rng = np.random.default_rng(1923)
        c = circular(rng,(9,4,16))
        b = rng.uniform(1.,50.,size=9)
        cap,_,_ = fixed_tangent(c,b,rounds=2)
        for _ in range(30):
            p = b[:,None]*rng.dirichlet(np.ones(4),size=9)
            C = c*np.sqrt(p[:,:,None])
            y = np.linalg.slogdet(np.eye(4)+C@H(C))[1]/LOG2
            self.assertTrue(np.all(y<cap))

    def test_shared_phase(self):
        rng = np.random.default_rng(1924)
        A = circular(rng,(5,3,26,16))
        b = rng.uniform(.1,80.,size=5)
        cap,state,_,initial = multi_phase(A,b)
        self.assertTrue(np.all(cap<=initial))
        for _ in range(50):
            x = np.exp(2j*np.pi*rng.uniform(size=(5,26)))
            p = b[:,None]*rng.dirichlet(np.ones(3),size=5)
            c = np.einsum("na,niab->nib",x.conj(),A)
            C = c*np.sqrt(p[:,:,None])
            y = np.linalg.slogdet(np.eye(3)+C@H(C))[1]/LOG2
            self.assertTrue(np.all(y<cap))
            T = np.eye(16)-state["L"]@H(state["L"])
            z = np.einsum("ni,nij,nij->n",state["weights"],c@T,c.conj()).real
            self.assertTrue(np.all(z<=state["delta"].sum(axis=1)))

    def test_all_matlab_checks(self):
        summary = json.loads((HERE/"native.json").read_bytes())
        self.assertEqual([x["index"] for x in summary["rows"]],list(range(35)))
        self.assertEqual((summary["checks"],summary["draws"],summary["primal"]),
                         (245000,35000,30000))
        with (HERE/"means.csv").open(newline="",encoding="utf-8") as f:
            means = list(csv.DictReader(f))
        self.assertEqual(len(means),35)
        for row,case in zip(summary["rows"],means):
            self.assertEqual(row["index"],int(case["case"]))
            self.assertGreater(min(row[k] for k in ("margin","cone","diagonal")),0.)
            self.assertLess(row["error"],2.e-7)
            data = [float(case[k+"_upper"]) for k in ("direct","random","any")]
            np.testing.assert_allclose(row["caps"],data,atol=2.e-7,rtol=0.)

    def test_individual_draws(self):
        for j in (0,6,11,21,34):
            q,w = recompute(j,4)
            rows,info = compare(j,q)
            self.assertGreater(info["minimum"],0.)
            if info["U"]==1:
                self.assertTrue(np.all(w["floors"]<w["caps"]))
            else:
                self.assertTrue(np.all(q["any_upper"]<=q["identity_upper"]))
            f = read_table(HERE/f"draws-{j:02d}.csv")
            for name,v in rows.items():
                np.testing.assert_allclose(f[name][:4],v,atol=2.e-7,rtol=0.)

    def test_stop_bounds(self):
        with (HERE/"methods.csv").open(encoding="utf8",newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),245)
        for i in range(35):
            q = source(i)
            data = read_table(HERE/f"draws-{i:02d}.csv")
            for row in (x for x in rows if int(x["case"])==i):
                method = row["method"]
                if method=="AO20":
                    self.assertEqual(row["max_flagged_gain"],"")
                    continue
                values = np.array(q["raw"][method])
                bound = data[row["cap"]+"_upper"]
                info = q["methods"][method]
                mask = np.zeros(len(values),dtype=bool)
                mask[np.array(info["blocked"]+info["limited"],dtype=int)] = True
                self.assertEqual((~mask).sum(),int(row["stopped"]))
                hi = np.where(mask,bound,values).mean()
                lo = np.where(mask,0.,values).mean()
                self.assertAlmostEqual(hi,float(row["max_replaced"]),places=8)
                self.assertAlmostEqual(lo,float(row["min_replaced"]),places=8)
                self.assertAlmostEqual(hi-values.mean(),float(row["max_flagged_gain"]),places=8)

    def test_all_retained_rates(self):
        for i in range(35):
            row = read_table(HERE/f"draws-{i:02d}.csv")
            q = source(i)
            for name,z in q["raw"].items():
                label = name.lower() if name in ("Direct","Random") else "any"
                gap = row[label+"_upper"]-z
                self.assertTrue(np.all(gap>0.))
                np.testing.assert_allclose(gap,row[name+"_gap"],atol=1.e-9,rtol=0.)


if __name__=="__main__":
    unittest.main()

