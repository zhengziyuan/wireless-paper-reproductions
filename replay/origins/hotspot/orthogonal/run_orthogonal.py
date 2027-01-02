"""Change only the first-stage energy metric of the shared 100 W study."""
import argparse
import json
from pathlib import Path

import numpy as np

from metrics_null import HERE, PARENT, catalogue, unpack, BLOCKS
import shared_study as shared
from channel import need
from instant_replay import pack

NEW = ("orthogonal", "balanced", "whitened")
METHODS = ("legacy",) + NEW
STARTS = 50
DRAWS = 1000


def original(index, root=PARENT):
    return json.loads((root/"common-fields"/f"field-{index:02d}.json").read_bytes())


def record(index, root=HERE):
    return json.loads((root/f"case-{index:02d}.json").read_bytes())


def angular_test(z, metrics):
    """Keep all shared-path correlation terms while changing the energy."""
    u = len(z["direct_mean"])
    rng = np.random.default_rng([1951, u])
    t = rng.normal(size=25)
    p = np.exp(1j*t)
    d = rng.normal(size=(3,25))
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    moment = shared.fields(z,p)[-u:].sum(axis=0)
    pair = []
    errors = {}
    for name,metric in metrics.items():
        f = shared.stage(z,metric)
        value, g = f(p)
        pair.append(float(np.vdot(metric,moment).real-value))
        worst = 0.
        for v in d:
            step = 2e-5
            lo,hi = [f(np.exp(1j*(t+s*v)))[0] for s in (-step,step)]
            error = abs((hi-lo)/(2*step)-float(v@g)) / max(1.,abs(value),np.linalg.norm(g))
            worst = max(worst,float(error))
        errors[name] = worst
    err = max(pair)-min(pair)
    need(err<1e-8 and max(errors.values())<1e-7, "unchanged rejection and phase derivative")
    return dict(derivative=errors, pair_spread=err)


def design(z, metric, gate, starts):
    attempts = []
    for seed in range(starts):
        entry,phase,w,sinr = shared.one(z,metric,gate,"TwoStage",seed)
        attempts.append(entry)
        if seed==0 or entry["score"]>selected["score"]:
            selected = entry
            state = phase,w,sinr
    p,w,sinr = state
    f = shared.stage(z,metric)
    value,g = f(p)
    start = shared.start_state(len(z["direct_mean"]),selected["seed"])[0]
    before = f(start)[0]
    scale = max(abs(before),1.)
    norm = float(np.linalg.norm(g))
    need(value>=before-1e-9*scale, "phase ascent")
    need(abs(norm/scale-selected["phase_norm"])<1e-9, "phase termination")
    return dict(index=selected["seed"], score=selected["score"], trials=attempts,
                phase=pack(p), W=pack(w), sinr=sinr.tolist(),
                surrogate=dict(before=before, after=value, raw_norm=norm, scale=scale))


def compute(index, starts=STARTS, blocks=BLOCKS):
    cases = shared.inputs()
    need(len(cases)==19 and 0<=index<19 and 1<=starts<=STARTS,"admitted case")
    label,db,u,gate = cases[index]
    cfg = shared.config(db,u)
    z = shared.model(cfg)
    metrics,diagnostics = catalogue(z,gate,db,u,blocks)
    checks = angular_test(z,metrics)
    states = {tag:design(z,metrics[tag],gate,starts) for tag in NEW}
    # The complete validation bank is generated only after selection.
    draws = shared.link(cfg,0,DRAWS)
    for state in states.values():
        state["mc"] = shared.score_sample(draws,"TwoStage",unpack(state["phase"]),
                           unpack(state["W"]),16-u,gate["target"])
    return dict(index=index,profile=label,db=db,U=u,target=gate["target"],starts=starts,
        metrics={name:pack(t) for name,t in metrics.items()},diagnostics=diagnostics,
        checks=checks,designs=states)


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--index",type=int,choices=range(19),default=0)
    arg.add_argument("--starts",type=int,default=STARTS)
    arg.add_argument("--output",type=Path)
    args = arg.parse_args()
    row = compute(args.index,args.starts)
    for tag,z in row["designs"].items():
        print(tag, "statistical", z["score"], "mean log rate", z["mc"]["mean"])
    if args.output:
        with args.output.open("x",encoding="utf8") as f:
            json.dump(row,f,allow_nan=False,ensure_ascii=False,separators=(",",":"))
            f.write("\n")


if __name__=="__main__":
    main()
