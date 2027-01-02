"""One hotspot leaves one spatial degree of freedom. Align all paths exactly."""
import argparse
from pathlib import Path

import numpy as np

from null_solver import ROOT, adj, peak, ACTIVE_LIMIT, ACTIVE_TOL
from report import POINTS, config, csv_text, load, decode, mean_se, require
from transfer import parameters, generate, limits
from instant_solver import run

SINGLE = tuple(j for j in range(35) if config(j)["users"] == 1)


def align(H, G, B):
    """Solve the Null and Trace phase objective for U=1 by triangle equality."""
    require(H.shape[1:] == (16, 16) and B.shape[1:] == (1, 25), "one hotspot")
    D = H[:, :15]
    D = D/np.linalg.norm(D, axis=-1, keepdims=True)
    basis, tri = np.linalg.qr(adj(D), mode="complete")
    require(np.min(abs(np.diagonal(tri, axis1=1, axis2=2))) > 1.e-10, "rank")
    v = basis[:, :, -1:]
    d = (H[:, 15:] @ v)[:, 0, 0]
    terms = B[:, 0, :]*(G @ v)[:, :, 0]
    # Zero terms have arbitrary phase. The angle of zero is set to zero.
    t = np.where(abs(d)>0., np.angle(d), 0.)[:, None] - np.where(abs(terms)>0., np.angle(terms), 0.)
    total = d + (terms*np.exp(1j*t)).sum(axis=1)
    upper = (abs(d)+abs(terms).sum(axis=1))**2
    actual = abs(total)**2
    q = dict(annihilation=peak(D @ v), norm=peak(np.linalg.norm(v, axis=1)-1.),
             relative_gap=peak((actual-upper)/np.maximum(1., upper)))
    require(max(q.values()) < 1.e-10, "triangle equality")
    return t, v, upper, q


def solve_one(i):
    require(i in SINGLE, "unsupported rank")
    cfg = parameters(*POINTS[i])
    with limits(100., 10.**.3):
        (H, G, B, _, base), rows, gate = generate(cfg, 1000)
        require(not gate["excluded"] and np.array_equal(rows, np.arange(1000)), "admissions")
        t, v, upper, q = align(H, G, B)
        z = run(H, G, B, t, base, "Random", iterations=ACTIVE_LIMIT, tolerance=ACTIVE_TOL)
        require(np.all(z["stopped"]) and peak(z["steps"]) == 0 and peak(z["power"]-100.) < 1.e-7
                and min(z["margin"]) >= -1.e-8, "one share, physical downlink")
        q.update(watts=peak(z["power"]-100.), min_margin=float(z["margin"].min()))
    return z["rates"][:, 0], (H, G, B, v, upper), q


def compare(root, i):
    rates, (H, G, B, v, upper), test = solve_one(i)
    rec = load(root, i)
    rows = []
    for scheme in ("Trust", "Normalized"):
        for m in ("Null", "Trace"):
            result = rec["results"][scheme+"_"+m]
            data, pending = decode(result)
            difference = rates-np.array(data["rate"])
            gaps = []
            for z in result["witnesses"]:
                j = z["index"]
                y = H[j, 15:] + (B[j]*np.exp(1j*np.array(z["theta"]))) @ G[j]
                reached = float(abs(y @ v[j])[0, 0]**2)
                gaps.append((upper[j]-reached)/max(1., upper[j]))
            require(min(gaps) >= -1.e-10, "upper bound")
            rows.append(dict(config(i), scale=scheme, metric=m, n=len(rates),
                             iterative_stops=len(rates)-len(pending), phase_steps=result["angle_steps"],
                             closed_rate=float(rates.mean()), rate_change=mean_se(difference)[0],
                             paired_se=mean_se(difference)[1], peak_change=peak(difference),
                             iterative_witness_gap=float(max(gaps)), **test))
    return rows


def report(root=ROOT):
    rows = [q for i in SINGLE for q in compare(root, i)]
    require(len(SINGLE) == 10 and len(rows) == 40, "single-user sweep")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=SINGLE)
    args = parser.parse_args()
    if args.case is None:
        rows = report()
        print(csv_text(rows), end="")
    else:
        y, _, checks = solve_one(args.case)
        print("Mean physical rate", y.mean(), "certificates", checks)
