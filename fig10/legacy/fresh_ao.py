"""New old-model AO runs for the missing five-hotspot records in Fig. 10."""
import argparse
import json
import math
import os
from pathlib import Path
import statistics
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
REPLAY = Path(os.environ.get("RELEASE_STAGE", HERE.parents[1] / "replay"))
HOT = REPLAY / "origins" / "hotspot"
sys.path.insert(0, str(HOT))
from paired_ao import history
from diagonal_qt import P, GAMMA

U, K, STEPS = 5, 11, 50
SEEDS = range(50, 100)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def terminal_check(scene, db, trial):
    """Reconstruct received powers from lengths and the final 16 beams."""
    w = np.asarray(trial["beam"]["real"]) + 1j * np.asarray(trial["beam"]["imag"])
    power = np.sum(abs(w)**2, axis=0)
    require(w.shape == (16, 16) and power.sum() <= 25 + 1e-6, "power budget")
    sat, panel, users = (np.asarray(scene[k]) for k in ("pos_array", "pos_unit", "pos_user"))
    wavelength = np.asarray(scene["lambda_c"]).item()

    def path(a, b):
        distance = np.linalg.norm(a[:, None] - b[None, :], axis=-1)
        return np.exp((-2j * np.pi / wavelength) * distance)

    s = 10.0**(db / 10)
    c = 100.0
    mu = np.ravel(scene["mu_S_u"])
    mg = np.asarray(scene["mu_S_0"]).item() * 0.04
    direct = np.sqrt(s * mu[:, None] / (1 + s)) * (path(users, sat) @ w)
    diffuse = mu[:, None] * power / (1 + s)
    ordinary = abs(direct[:K])**2 + diffuse[:K]
    signal = ordinary[:, :K].diagonal().copy()
    ordinary[np.arange(K), np.arange(K)] = 0
    ratios = signal / (1 + ordinary.sum(axis=1))
    reflected = path(panel, sat) @ w
    spread = diffuse[K:] + mg / (1 + s) * (
        len(panel) * power + s / (1 + c) * np.sum(abs(reflected)**2, axis=0))
    ground = path(users[K:], panel) * math.sqrt(mg * s * c / ((1 + s) * (1 + c)))

    def rates(theta):
        mean = direct[K:] + (ground * np.exp(1j * np.asarray(theta))) @ reflected
        received = abs(mean)**2 + spread
        desired = received[:, K:].diagonal().copy()
        received[np.arange(U), K + np.arange(U)] = 0
        interference = received.sum(axis=1)
        return [float(np.log2(1 + desired / (interference + n)).sum()) for n in (0, 1)]

    recovered = rates(trial["entering"]) + rates(trial["angles"]) + [float(min(ratios))]
    recorded = [trial[k] for k in ("terminal", "rate", "synchronized", "noise_included", "protected")]
    error = float(np.max(np.abs(np.subtract(recovered, recorded))))
    require(error < 1e-7, "independent physical check")
    return dict(check_error=error, power=float(power.sum()), min_user=1 + int(np.argmin(ratios)),
                ratios=ratios.tolist())


def batch(scene, db):
    trials = []
    for seed in SEEDS:
        t = history(scene, db, seed, True)
        require(t["steps"] == len(t["history"]) == STEPS and t["scalar"], "legacy schedule")
        row = {k: t[k] for k in (
            "seed", "terminal", "rate", "synchronized", "noise_included", "protected",
            "passive_pass", "accepted", "noise_declines", "max_violation", "max_dual_gap")}
        row.update(terminal_check(scene, db, t))
        trials.append(row)
    # Use the last pre-phase SIR for selection, as in the old log.
    w = max(trials, key=lambda v: v["terminal"])
    return dict(db=db, U=U, scheme="AO", taps="scalar", n=len(trials),
                iterations=STEPS * len(trials), chosen=w["seed"], best=w["terminal"],
                best_unit=w["rate"], best_post=w["synchronized"],
                best_post_unit=w["noise_included"], best_min=w["protected"],
                all_protected=sum(t["protected"] >= GAMMA - 1e-6 for t in trials),
                mean=statistics.fmean(t["terminal"] for t in trials),
                mean_post=statistics.fmean(t["noise_included"] for t in trials),
                phase_stationary=sum(t["passive_pass"] for t in trials),
                max_check_error=max(t["check_error"] for t in trials),
                max_violation=max(t["max_violation"] for t in trials),
                max_dual_gap=max(t["max_dual_gap"] for t in trials),
                trials=trials)


def run(dbs=(0, 10, 20)):
    scene = json.loads((HOT / "scenes.json").read_bytes())[U - 1]
    require(scene["U"] == U and P == 25 and GAMMA == 0.5, "historical parameters")
    require(dbs and len(set(dbs)) == len(dbs) and set(dbs) <= {0, 10, 20}, "satellite factors")
    out = dict(rows=[batch(scene, db) for db in dbs])
    json.dumps(out, allow_nan=False)
    return out


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--out", type=Path, required=True, help="new JSON file")
    destination = arg.parse_args().out
    if destination.exists():
        raise FileExistsError(destination)
    data = run()
    with destination.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(data, f, allow_nan=False, indent=2)
        f.write("\n")
