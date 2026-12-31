"""Replay terminal beam powers by direct evaluators and validate all labels."""
from __future__ import annotations
import json

import numpy as np

from channels import HERE, require, lattice, population, load_bank, steering
from plan import plan
from metrics import interval


def scalar_rates(h, power, mrt_amplitude=None):
    """Independent Gram-row MRT formula and ZF via Moore–Penrose vectors."""
    n, m = h.shape[-2:]
    gram = h.conj().swapaxes(-1, -2)@h
    norm = np.diagonal(gram, axis1=-1, axis2=-2).real
    if mrt_amplitude is None:
        p = power*norm/norm.sum(axis=-1, keepdims=True)
    else:
        p = mrt_amplitude
    a = abs(gram)**2*(p/norm)[..., None, :]
    idx = np.arange(m)
    a[..., idx, idx] = 0.
    mrt = np.log2(1+p*norm/(1.+a.sum(axis=-1))).sum(axis=-1)
    inverse = np.linalg.pinv(h)
    cost = (abs(inverse)**2).sum(axis=-1)
    zf = np.log2(1.+(power/m)/cost).sum(axis=-1)
    # Water levels using an explicit active set, with a separate relaxation.
    raw = (power+cost.sum(axis=-1, keepdims=True))/m-cost
    relaxed = np.log2(1+raw/cost).sum(axis=-1)
    active = np.ones_like(cost, bool)
    for _ in range(m):
        level = (power + (cost*active).sum(axis=-1))/active.sum(axis=-1)
        q = level[..., None]-cost
        if np.all(q[active] >= -1e-13):
            break
        active &= q >= 0.
    pzf = np.where(active, np.maximum(q, 0.), 0.)
    wf = np.log2(1.+pzf/cost).sum(axis=-1)
    require(np.max(abs(pzf.sum(axis=-1)-power)) <= 1e-10, "ZF allocation")
    return dict(MRT=mrt, ZF=zf, water=wf, relaxed=relaxed, negative=int((raw.min(axis=-1)<-1e-12).sum()))


def direct(t, u, b, z, kappa):
    phi = np.einsum("sij,skj->sik", t, u)
    carrier = np.cos(2*np.pi*phi) + 1j*np.sin(2*np.pi*phi)
    return carrier[:, None]*np.sqrt(kappa/(kappa+1.)*b[:, None, None, :]) + z/np.sqrt(kappa+1.)


def validate_terminal(record, bank, qt=None):
    cfg = record["setup"]
    n, m, k, p = [cfg[v] for v in ("n", "m", "kappa", "power")]
    require(cfg == plan()[record["key"]] and record["ids"] == list(range(50)), "protocol")
    u, b, z = population(bank, n, m, range(50))
    box = np.array([n/4, 1.])*cfg["aperture"]
    dmin = 1e5
    wall = 1e5
    errors = {}
    for mode in ("MRT", "ZF"):
        row = record[mode]
        t = np.array(row["positions"])
        require(t.shape == (50, n, 2), "position dimensions")
        for i in range(n):
            for j in range(i):
                dmin = min(dmin, float(np.min(np.linalg.norm(t[:, i]-t[:, j], axis=1))))
        wall = min(wall, float(np.min(box-abs(t))))
        require(dmin >= .5-2e-9 and wall >= -2e-9, "spacing or bounds")
        h = direct(t, u, b, z, k)
        v = scalar_rates(h, p)[mode]
        errors[mode] = float(abs(v.mean(axis=1)-row["mean"]).max())
        require(np.min(np.array(row["objective"])-row["bound"]) >= -1e-8 and
                np.min(np.array(row["objective"])-row["initial"]) >= -1e-8 and
                len(row["relative"]) == 50 and
                np.max(row["relative"]) < 5e-5 and np.min(row["relative"]) >= -1e-8,
                "objective and first stop")
        a = row["diagnostics"]
        require(max(a["primal_ratio"], a["support_ratio"]) <= 1 and
                min(a["lower_slack"], a["increase"]) >= -1e-8, "inner checks")
        if cfg["trace"]:
            trace = row["trace"]
            x = direct(np.array(trace["terminal"]), u, b, z, k)
            estimate = scalar_rates(x, p)[mode].mean()
            errors[mode+"_600"] = float(abs(estimate-trace["curves"]["iid"]["mean"][-1]))
    if cfg["fixed"]:
        hf = direct(np.tile(lattice(n, .5), (50, 1, 1)), u, b, z, k)
        fixed = record["fixed"]
        test = scalar_rates(hf, p)
        require(test["negative"] == fixed["negative"], "negative powers")
        for s, j in [("MRT", "matched_MRT"), ("ZF", "matched_ZF"), ("water", "ZF"),
                     ("relaxed", "relaxed_ZF")]:
            errors[j] = float(abs(test[s].mean(axis=1)-fixed["mean"][j]).max())
        if qt and "power" in qt:
            P = np.array(qt["power"]).reshape(50, 10, m)
            require(P.min() >= 0 and P.sum(axis=2).max() <= p+1e-10, "power")
            rate = scalar_rates(hf, p, P)["MRT"].mean(axis=1)
            errors["qt"] = float(abs(rate-qt["mean"]).max())
    require(max(errors.values()) < 1e-7, f"rate verification {errors}")
    return dict(key=record["key"], errors=errors, min_spacing=dmin, min_margin=wall)


def read_key(key):
    require(key in plan(), "unknown key")
    return json.loads((HERE/"results"/f"{key}.json").read_bytes())


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", choices=sorted(plan()))
    a = parser.parse_args()
    point = read_key(a.key)
    print(validate_terminal(point, load_bank(), point.get("qt")))
