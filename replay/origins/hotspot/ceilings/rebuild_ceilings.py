"""Recompute instantaneous-CSI ceilings using the physical 100 W input bank."""
from pathlib import Path
import argparse
import csv
import json
import io
import sys

import numpy as np
from scipy.io import savemat
from price_limit import (whitening, fixed_tangent, single_link, stack_blocks, need,
                         POWER, TARGET, FEEDS, CELLS)
from phase_limit import single_phase, multi_phase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0,str(ROOT))
from transfer import parameters, grid, describe
from channel import link

COUNT = 1000
METHODS = ("Direct","Random","Trust","AO20","Alternating","Joint","Normalized")
KINDS = ("direct","random","any")


def source(index):
    return json.loads((ROOT/"transferred"/f"case-{index:02d}.json").read_bytes())


def instance(index):
    need(0<=index<35, "primary settings")
    panel,j = grid()[index]
    cfg = parameters(panel,j)
    description = describe(cfg)
    need((description["watts"],description["threshold"],description["cells"])==
         (POWER,TARGET,CELLS), "shared physical limits")
    return cfg


def prove(batch):
    h,G,r,t = batch
    n,u,m = r.shape
    k = FEEDS-u
    g = h[:,:k]
    direct = h[:,k:]
    random = direct+(r*np.exp(1j*t[:,None,:]))@G
    A = stack_blocks(direct,r,G)
    v,b,R,check = whitening(g)
    witness = dict(protected=v)
    columns = dict(remaining_W=b,cone_slack=check)
    if u==1:
        for name,c in (("direct",direct),("random",random)):
            lo,hi,q,margin = single_link(g,c,v)
            columns[name+"_upper"] = hi
            columns[name+"_lower"] = lo
            columns["cone_slack"] = np.minimum(columns["cone_slack"],margin)
            witness[name] = q
        lo,hi,proof,delta,margin,local,coupled = single_phase(g,A[:,0],v,b,R,columns["random_upper"])
        columns.update(any_upper=hi, any_lower=lo, proposed_fixed_width=delta,
                       tangent_upper=local,coupled_upper=coupled)
        columns["cone_slack"] = np.minimum(columns["cone_slack"],margin)
    else:
        for name,c in (("direct",direct),("random",random)):
            hi,p,gap = fixed_tangent(c@R,b)
            columns[name+"_upper"] = hi
            columns[name+"_tangent"] = gap
            witness[name] = p
        hi,proof,j,init = multi_phase(A@R[:,None],b)
        columns.update(any_upper=hi, round=j, identity_upper=init)
    witness.update(proof)
    witness["caps"] = np.stack([columns[k+"_upper"] for k in KINDS],axis=1)
    if u==1:
        witness["floors"] = np.stack([columns[k+"_lower"] for k in KINDS],axis=1)
    return columns,witness


def combined(items):
    return {k:np.concatenate([r[k] for r in items],axis=0) for k in items[0]}


def recompute(index,draws=COUNT):
    """The ceiling is complete before any returned rate is read."""
    cfg = instance(index)
    samples = link(cfg,0,draws)
    values = []
    exchange = []
    for j in range(0,draws,100):
        x,y = prove([a[j:j+100] for a in samples])
        values.append(x)
        exchange.append(y)
    return combined(values),combined(exchange)


def class_of(name):
    need(name in METHODS,"method")
    return name.lower() if name in METHODS[:2] else "any"


def validate_waves(cfg,q):
    """Independent score reconstruction on the retained physical witnesses."""
    u = cfg["user"]
    j = FEEDS-u
    h,G,b,t = link(cfg,0,18)
    count = 0
    high = [0.]*3
    for label,state in q["methods"].items():
        need(state["max_error"]<1.e-7 and state["min_margin"]>=-1.e-8,"saved feasibility")
        rates = np.array(q["raw"][label])
        need(abs(state["mean"]["mean"]-rates.mean())<1.e-8, "saved mean")
        need([a["draw"] for a in state["samples"]]==[0,17], "retained beam samples")
        for z in state["samples"]:
            d = z["draw"]
            C = h[d].copy()
            angle = np.asarray(z["angles"])
            if label=="Random":
                need(max(abs(angle-t[d]))<1.e-9,"fixed random phase")
            if label!="Direct":
                C[j:] += b[d]@(np.exp(1j*angle[:,None])*G[d])
            W = np.asarray(z["beam"]["real"])+1j*np.asarray(z["beam"]["imag"])
            received = abs(C@W)**2
            wanted = received.diagonal().copy()
            np.fill_diagonal(received,0.)
            ratio = wanted/(1.+received.sum(axis=1))
            y = np.log2(1.+ratio[j:])
            high[0] = max(high[0],abs(np.linalg.norm(W)**2-POWER))
            high[1] = max(high[1],TARGET-ratio[:j].min())
            high[2] = max(high[2],abs(y.sum()-rates[d]),max(abs(y-z["rates"])))
            count += 1
    need(count==12 and high[0]<1.e-7 and high[1]<1.e-8 and high[2]<2.e-7,"physical samples")
    return count,list(map(float,high))


def compare(index,columns):
    cfg = instance(index)
    q = source(index)
    panel,j = grid()[index]
    need(q["description"]==describe(cfg) and (q["panel"],q["index"])==(panel,j),"same input")
    need(q["n"]==q["admission"]["admitted"]==COUNT and not q["admission"]["excluded"],"same draws")
    n = len(columns["any_upper"])
    need(set(q["raw"])==set(METHODS) and 0<n<=COUNT,"method population")
    rates = {}
    gaps = {}
    for label in METHODS:
        all_rates = np.array(q["raw"][label])
        need(len(all_rates)==COUNT and all_rates.min()>=0.,"saved scores")
        rates[label] = all_rates[:n]
        group = class_of(label)
        gap = columns[group+"_upper"]-rates[label]
        need(np.min(gap)>0.,f"negative slack for {label}")
        gaps[label+"_gap"] = gap
        if cfg["user"]==1 and label in METHODS[:2]:
            need(np.max(gap)<1.e-4 and np.min(rates[label]-columns[group+"_lower"])>-2.e-7,
                 "fixed single terminal rate")
    rows = dict(draw=np.arange(n),**columns,**gaps)
    selected = np.stack([rates[m] for m in METHODS[2:]]).max(axis=0)
    rows["best_gap"] = columns["any_upper"]-selected
    need(np.isfinite(np.array(list(rows.values()))).all(),"finite certificate")
    count,errors = validate_waves(cfg,q)
    stats = dict(case=index, panel=panel, point=j, U=cfg["user"], n=n, beams=count,
                 power_max_W=errors[0], deficit=errors[1], sample_error=errors[2],
                 min_cone=float(columns["cone_slack"].min()),
                 minimum=float(min(x.min() for x in gaps.values())))
    for name in KINDS:
        stats[name] = float(columns[name+"_upper"].mean())
    stats["best"] = float(selected.mean())
    stats["gap"] = float(rows["best_gap"].mean())
    if cfg["user"]==1:
        stats["width"] = float((columns["any_upper"]-columns["any_lower"]).mean())
    return rows,stats


def table(columns):
    output = io.StringIO(newline="")
    writer = csv.writer(output,lineterminator="\n")
    writer.writerow(columns)
    for row in zip(*columns.values(),strict=True):
        writer.writerow([format(x,".13g") for x in row])
    return output.getvalue()


def export(path,witness):
    with path.open("xb") as f:
        savemat(f,witness,appendmat=False,do_compression=False,oned_as="column")


def read_table(path):
    data = np.genfromtxt(path,delimiter=",",names=True)
    return {k:data[k] for k in data.dtype.names}


def run(index,folder=None):
    columns,proof = recompute(index)
    rows,status = compare(index,columns)
    stored = read_table(HERE/f"draws-{index:02d}.csv")
    need(list(stored)==list(rows),"columns")
    for name,values in stored.items():
        need(max(abs(values-rows[name]))<2.e-7,"numerical replay "+name)
    if folder is not None:
        folder.mkdir(exist_ok=True)
        export(folder/f"proof-{index:02d}.mat",proof)
    return status


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--cases",nargs="+",type=int,choices=range(35),default=[0])
    group.add_argument("--all",action="store_true")
    parser.add_argument("--export",type=Path,help="new certificate files for independent MATLAB checks")
    args = parser.parse_args()
    for i in (range(35) if args.all else args.cases):
        print(json.dumps(run(i,args.export)))

