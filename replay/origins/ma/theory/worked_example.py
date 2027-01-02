"""One new Figure 5 point and independent checks of the two statistical designs."""
from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import beta, hyp1f1

MA = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(MA), str(MA/"regeneration")]
from channels import lattice, load_bank, population, require
from archive import bm, inspect_feasible, region
from source_point import changes, point

KEY = "p-100-30"
N, M, K, P = 6, 5, 100., 1.
MODES = ("MRT", "ZF")


def interval(values):
    x = np.asarray(values)
    require(x.shape == (50,) and np.isfinite(x).all(), "paired layout means")
    return {"mean": float(x.mean()), "se": float(x.std(ddof=1)/np.sqrt(len(x)))}


def inverse_moment(rank, noncentrality):
    """E[1/||CN(mu, I)||²] where ||mu||² is the noncentrality."""
    x = np.asarray(noncentrality)
    require(rank > 1 and np.all(x >= 0), "inverse moment needs rank > 1")
    return hyp1f1(1., float(rank), -x)/(rank-1)


def check_identities():
    """Integrate the inverse moment and its beta average independently."""
    beta_error = gamma_error = 0.
    count = 0
    for n, m in ((2, 1), (4, 2), (4, 3), (6, 5), (8, 5)):
        rank = n-m+1
        for delta in (0., 1e-9, .5, 10., 100., 3000.):
            # With u = L(1-t), the omitted integral is at most exp(-80)/L.
            L = max(1., n-2+delta)
            direct = quad(lambda u: (1-u/L)**(n-2)*np.exp(-delta*u/L)/L,
                          0., min(L, 80.), epsabs=1e-13, epsrel=1e-13)[0]
            exact = inverse_moment(n, delta)
            gamma_error = max(gamma_error, abs(exact-direct))
            if m > 1:
                def integrate(p):
                    return (p**(rank-1)*(1-p)**(m-2)*inverse_moment(rank, delta*p)
                            /beta(rank, m-1))
                average = quad(integrate, 0., 1., points=[.01, .1],
                               epsabs=1e-13, epsrel=1e-13)[0]
            else:
                average = direct
            tighter = (n-1)/(n-m)*exact
            beta_error = max(beta_error, abs(average-tighter))
            require(0 < tighter <= 1/((n-m)*(1+delta/n))+1e-12, "scalar envelope")
            count += 1
    require(max(gamma_error, beta_error) < 1e-11, "integral identities")
    return dict(cases=count, inverse_moment_error=float(gamma_error),
                beta_average_error=float(beta_error))


def slow(t, u, b):
    """Statistical design values and quantities for the first user."""
    g = P*b
    alpha = K/(1+K)
    steering = np.exp(2j*np.pi*(t@u.T))
    s = steering.conj().T@steering
    c = N*(1-alpha**2)
    cross = g[:, None]*g[None, :]*(c+alpha**2*abs(s)**2)
    np.fill_diagonal(cross, 0.)
    target = (N*N+c)*g**2
    loss = N*g.sum()+cross.sum(axis=1)
    mrt = np.log2(1+target/loss)
    covariance = (1-alpha)*np.eye(M)+alpha*s/N
    diagonal = np.linalg.solve(covariance, np.eye(M)).diagonal().real
    eta = (N-M)/M*g
    zf = np.log2(1+eta/diagonal)
    return {
        "MRT": dict(objective=float(mrt.sum()), target=float(target[0]),
                    denominator=float(loss[0]), contribution=float(mrt[0])),
        "ZF": dict(objective=float(zf.sum()), inverse_diagonal=float(diagonal[0]),
                   eta=float(eta[0]), contribution=float(zf[0])),
    }


def zf_envelopes(t, u, b):
    """Deterministic rate bounds in the independent Rician model."""
    steering = np.exp(2j*np.pi*(t@u.T))
    _, sigma, vh = np.linalg.svd(np.sqrt(K)*steering, full_matrices=False)
    scale = (1+K)/(P*b)
    weights = abs(vh.T)**2
    rough = scale*(weights@(1/(1+sigma**2/N)))/(N-M)
    sharp = scale*(weights@inverse_moment(N, sigma**2))*(N-1)/(N-M)
    require(np.min(rough-sharp) >= -1e-11, "ordered inverse moment bounds")
    original = np.log2(1+1/(M*rough))
    improved = np.log2(1+1/(M*sharp))
    upper = np.log2(1+(N-M+1+K*N)/(M*scale))
    require(min(upper-improved) >= -1e-10, "rate envelopes")
    return dict(surrogate=float(original.sum()), tighter_lower=float(improved.sum()),
                upper=float(upper.sum()), singular_squares=(sigma**2).tolist(),
                inverse_upper=rough.tolist(), tighter_inverse_upper=sharp.tolist())


def first_step(mode, u, b):
    """One released coordinate step, checked against a separate objective."""
    t = lattice(N, 2.)
    stats = bm.stats_mrt if mode == "MRT" else bm.stats_zf
    args = stats(t[None], 0, u[None], (P*b)[None], K)
    delta, inc, _, support_ratio, _ = bm.solve_row(t[None], 0, region(N, 2.), args, True)
    gradient = bm.improvement(np.zeros_like(delta), *args[1:])[1][0]
    derivatives = []
    for direction in np.eye(2):
        def f(h):
            x = t.copy()
            x[0] += h*direction
            return slow(x, u, b)[mode]["objective"]
        h = 1e-5
        derivatives.append((8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h))
    error = float(max(abs(gradient-derivatives)))
    require(error < 1e-7, "coordinate derivative")
    original = float(args[0][0])
    t[0] += delta[0]
    lower = original+float(inc[0])
    actual = slow(t, u, b)[mode]["objective"]
    require(original <= lower+1e-10 and lower <= actual+1e-9, "minorant")
    gap, wall = inspect_feasible(t, region(N, 2.))
    return dict(before=original, gradient=gradient.tolist(), derivative_error=error,
                rho=args[2][0].tolist(), step=delta[0].tolist(), lower=lower,
                after=actual, minimum_gap=gap, wall_margin=wall,
                support_upper=float(support_ratio[0]*1e-10*max(1., abs(original))))


def fields(t, u, b, noise):
    """Power-normalized channels. The input diffuse field includes sqrt(b)."""
    a = np.exp(2j*np.pi*(t@u.T))
    h = np.sqrt(P/(1+K))*(np.sqrt(K*b)[None, None]*a[None]+noise)
    return a, h


def matched(h):
    y = h.conj().swapaxes(-1, -2)@h
    norm = y.diagonal(axis1=1, axis2=2).real.copy()
    total = norm.sum(axis=1, keepdims=True)
    useful = norm**2/total
    ids = np.arange(M)
    y[:, ids, ids] = 0.
    leakage = (abs(y)**2).sum(axis=-1)/total
    return useful, leakage, norm/total


def projected(h, a=None, b=None):
    """ZF by projection away from the other users. No Gram inverse is formed."""
    values = []
    conditional = []
    for j in range(M):
        left = np.delete(h, j, axis=2)
        q = np.linalg.qr(left, mode="complete")[0][:, :, M-1:]
        vh = q.conj().swapaxes(-1, -2)
        gain = np.sum(abs(vh@h[:, :, j:j+1])**2, axis=(1, 2))
        require(gain.min() > 0, "full rank")
        values.append(gain)
        if a is not None:
            noncentrality = K*np.sum(abs(vh@a[:, j])**2, axis=1)
            conditional.append(inverse_moment(N-M+1, noncentrality)*(1+K)/(P*b[j]))
    return np.array(values).T, np.array(conditional).T


def water_level(cost):
    """Bisection on the physical power-fraction simplex."""
    lo = cost.min(axis=1, keepdims=True)
    hi = lo+1
    for _ in range(60):
        mid = (lo+hi)*.5
        low = np.maximum(0., mid-cost).sum(axis=1, keepdims=True) < 1.
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    power = np.maximum(0., hi-cost)
    require(max(abs(power.sum(axis=1)-1.)) < 1e-11, "power budget")
    return power


def score(h, mode, a=None, b=None):
    conditional = None
    if mode == "MRT":
        signal, interference, fractions = matched(h)
    else:
        gain, conditional = projected(h, a, b)
        signal = gain/M
        interference = np.zeros_like(gain)
        fractions = np.full_like(gain, 1/M)
    sinr = signal/(1.+interference)
    rate = np.log2(1.+sinr)
    total = rate.sum(axis=1)
    require(np.isfinite(total).all(), "physical rate")
    first = dict(power_fraction=float(fractions[0, 0]), signal=float(signal[0, 0]),
                 interference=float(interference[0, 0]), sinr=float(sinr[0, 0]),
                 rate=float(rate[0, 0]), total=float(total[0]))
    return total, first, conditional


def compute():
    tests = check_identities()
    bank = load_bank()
    solution = point(KEY, bank)
    source, joint = solution["results"], solution["refined"]
    cfg = source["setup"]
    require((cfg["n"], cfg["m"], cfg["kappa"], cfg["power"]) == (N, M, K, P), "setup")
    repairs = changes({KEY: solution})
    u, b, stored = population(bank, N, M, range(50))
    extra = population(bank, N, M, range(50), fresh=1000)[2]
    first = dict(b=float(b[0, 0]), direction=u[0, 0].tolist(),
                 distance_m=float((1e7/b[0, 0])**(1/2.8)))
    rows = []
    relaxed, first_negative, discrepancies = [], None, []
    for g in range(50):
        z = np.concatenate((stored[g], extra[g]))
        row = dict(layout=g)
        for mode in MODES:
            seq = source[mode]
            joint_record = joint[mode]
            corrected = repairs.get((KEY, mode), {}).get(g)
            if corrected is None:
                require(joint_record["passed"][g], "slow position certificate")
                t = np.array(joint_record["positions"][g])
                expected, design = joint_record["mean"][g], joint_record["objective"][g]
            else:
                t = np.array(corrected["variable"])
                expected, design = corrected["rate"], corrected["objective"]
            separation, wall = inspect_feasible(t, region(N, 2.), eps=1e-8)
            law = slow(t, u[g], b[g])[mode]
            a, h = fields(t, u[g], b[g], z)
            total, example, conditional = score(h, mode, a, b[g])
            row["coordinate_"+mode] = seq["mean"][g]
            row["stat_"+mode] = law["objective"]
            row["MA_"+mode] = float(total[:10].mean())
            row["fresh_"+mode] = float(total[10:].mean())
            discrepancies.extend([abs(law["objective"]-design), abs(total[:10].mean()-expected)])
            if g == 0:
                first[mode] = dict(step=first_step(mode, u[g], b[g]),
                    stop=seq["first"][g], coordinate_objective=seq["objective"][g],
                    coordinate_rate=seq["mean"][g], selected=joint_record["selected"][g],
                    minimum_gap=separation, wall_margin=wall, joint=t.tolist(),
                    statistical=law, draw_zero=example, ten_draw_rate=row["MA_"+mode])
            if mode == "ZF":
                bounds = zf_envelopes(t, u[g], b[g])
                discrepancies.append(abs(law["objective"]-bounds["surrogate"]))
                row["tighter_ZF_lower"] = bounds["tighter_lower"]
                row["ZF_upper"] = bounds["upper"]
                # Only a diagnostic. Do not test a population inequality as a
                # pass/fail condition on a finite Monte Carlo mean.
                estimate = conditional[10:].mean(axis=0)
                row["max_conditional_ratio"] = float(max(estimate/bounds["tighter_inverse_upper"]))
                if g == 0:
                    first["ZF"].update(bounds=bounds, conditional_estimate=estimate.tolist())
        h = fields(lattice(N, .5), u[g], b[g], z)[1]
        row["fresh_fixed_shared_MRT"] = float(score(h[10:], "MRT")[0].mean())
        cost = 1./projected(h)[0]
        power = water_level(cost)
        water = np.log2(1+power/cost).sum(axis=1)
        augmented = (1+cost[:10].sum(axis=1, keepdims=True))/M-cost[:10]
        relaxed.extend(np.log2(1+augmented/cost[:10]).sum(axis=1).tolist())
        row["FPA_ZF"] = float(water[:10].mean())
        row["fresh_fixed_water_ZF"] = float(water[10:].mean())
        row["fresh_fixed_equal_ZF"] = float(np.log2(1+1/(M*cost[10:])).sum(axis=1).mean())
        negative = np.flatnonzero(augmented.min(axis=1) < -1e-12)
        row["negative_relaxed"] = int(len(negative))
        if first_negative is None and len(negative):
            j = int(negative[0])
            first_negative = dict(layout=g, draw=j, cost=cost[j].tolist(),
                relaxed_fraction=augmented[j].tolist(), feasible_fraction=power[j].tolist(),
                relaxed_rate=float(relaxed[10*g+j]), physical_rate=float(water[j]))
        discrepancies.append(abs(source["fixed"]["mean"]["ZF"][g]-water[:10].mean()))
        for label in ("MRT", "OPT"):
            row["FPA_"+label] = solution["retained"][label]["mean"][g]
        rows.append(row)
    require(max(discrepancies) < 1e-7, "direct rates, design and SVD checks")
    groups = {k: interval([r[k] for r in rows]) for k in rows[0] if k not in
              ("layout", "negative_relaxed", "max_conditional_ratio")}
    paired = {}
    for mode, label in (("MRT", "shared_MRT"), ("ZF", "equal_ZF"), ("ZF", "water_ZF")):
        paired[label] = interval([r["fresh_"+mode]-r["fresh_fixed_"+label] for r in rows])
    summary = dict(setting=KEY, setup=cfg, first_layout=first, groups=groups,
                   fresh_ma_minus_fixed=paired, first_negative=first_negative,
                   negative_count=sum(r["negative_relaxed"] for r in rows),
                   relaxed_fixed_ZF=float(np.mean(relaxed)), inverse_identities=tests,
                   max_direct_error=float(max(discrepancies)))
    return summary, rows


def render(summary, rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return {"example.json": json.dumps(summary, indent=2, allow_nan=False)+"\n",
            "layouts.csv": stream.getvalue()}


def compare(folder):
    """Run only after calculation. No reference number enters compute()."""
    summary = json.loads((folder/"example.json").read_bytes())
    with (folder/"layouts.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    require([int(x["layout"]) for x in rows] == list(range(50)), "layout order")
    with (MA/"curves"/"fig05.csv").open(encoding="utf8") as f:
        target = [r for r in csv.DictReader(f) if r["x"] == "30"]
    require(len(target) == 5, "Figure 5 controls")
    errors = {}
    for ref in target:
        column = ref["curve"].replace("-", "_")
        physical = interval([float(r[column]) for r in rows])
        check = summary["groups"][column]
        errors[ref["curve"]] = max(max(abs(physical[k]-check[k]),
                                       abs(physical[k]-float(ref[label])))
                                    for k, label in (("mean", "value"), ("se", "se")))
    require(max(errors.values()) < 1e-6, "Figure 5 post-computation comparison")
    return errors


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    action = cli.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path, help="new output folder for a complete solve")
    action.add_argument("--compare", type=Path, help="check a completed example against Figure 5")
    action.add_argument("--identities", action="store_true", help="test the scalar moment formulas")
    options = cli.parse_args()
    if options.identities:
        print(check_identities())
    elif options.compare:
        print(compare(options.compare))
    else:
        options.output.mkdir(parents=True, exist_ok=False)
        result, layouts = compute()
        for name, data in render(result, layouts).items():
            with (options.output/name).open("xb") as f:
                f.write(data.encode("utf8"))
        print(result["groups"])
