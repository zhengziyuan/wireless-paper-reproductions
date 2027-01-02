"""Return scores for frozen MA restart choices. No optimization at this step."""
import argparse
from pathlib import Path
import numpy as np
from scipy.io import savemat
from restart_design import (SOURCE, FULL, HERE, MODES, SIZES, LAYOUTS, METHODS,
                            ENDPOINTS, RANKED, LATTICE, prefix, load, require,
                            bounds, objectives, order, picks, read_design)
from channels import load_bank, population
from archive import score, inspect_feasible

ORIGINAL = 10
FRESH = 1000
ORDERS = ("raw","sorted")
WITNESS = {"raw":("base","mixed","dense","polished"),"sorted":("mixed",)}
RANK_ID = np.array([ENDPOINTS.index(k) for k in RANKED])
TOL = 1.e-8


def write(file,fields):
    with file.open("xb") as stream:
        savemat(stream,fields,appendmat=False,do_compression=False,oned_as="column")


def exchange(folder):
    """Export the exact common 1,000 draws in five blocks for MATLAB."""
    folder.mkdir(exist_ok=True)
    bank = load_bank()
    for a in range(0,LAYOUTS,10):
        z = population(bank,6,5,range(a,a+10),fresh=FRESH)[2]
        write(folder/f"fresh-{a:02d}.mat",dict(first=a,fields=z))


def samples(n):
    bank = load_bank()
    u,b,z = population(bank,n,n-1,range(LAYOUTS))
    z2 = population(bank,n,n-1,range(LAYOUTS),fresh=FRESH)[2]
    require(np.array_equal(z2,population(bank,6,5,range(LAYOUTS),fresh=FRESH)[2][:,:,:n,:n-1]),
            "nested scatter exchange")
    return u,b,np.concatenate((z,z2),axis=1)


def test_rank(criterion,draws,index):
    """Descriptive diagnostic. All ten arrays are fixed before evaluation."""
    x = draws[RANK_ID]
    y = x[:,ORIGINAL:]
    q = criterion[RANK_ID]
    i,j = np.triu_indices(len(q),1)
    difference = q[i]-q[j]
    use = abs(difference)>TOL
    require(RANKED[index] in RANKED and q.max()-q[index]<TOL,"statistical pick")
    pair = y[i]-y[j]
    errors = pair.std(axis=1,ddof=1)/np.sqrt(FRESH)
    train = (x[i,:ORIGINAL]-x[j,:ORIGINAL]).mean(axis=1)
    delta = pair.mean(axis=1)
    robust = use & (abs(delta)>np.maximum(TOL,2.*errors))
    def count(z):
        return int(z.sum())
    def agree(s):
        return np.sign(difference)*s>TOL
    h = y.reshape(len(q),2,FRESH//2).mean(axis=2)
    a,b = h.argmax(axis=0)
    inside = ((h[a,0]-h[index,0])+(h[b,1]-h[index,1]))/2
    outside = ((h[a,1]-h[index,1])+(h[b,0]-h[index,0]))/2
    require(inside>=-TOL,"within-split optimum")
    return dict(pairs=len(i),distinct=count(use),
                original_agree=count(use & agree(train)),
                fresh_agree=count(use & agree(delta)),
                clear=count(robust),clear_agree=count(robust & agree(delta)),
                fresh_ties=count(use & (abs(delta)<=TOL)),
                pair_se=errors.tolist(),first=RANKED[a],second=RANKED[b],
                fit_gain=float(inside),test_gain=float(outside),
                apparent_best_gain=float(y.mean(axis=1).max()-y[index].mean()))


def returns(z,points,criterion,mode,u,b,selected):
    n = points.shape[1]
    box,center = bounds(n)
    spacing,margin = inspect_feasible(points-center,box,.5,2.5e-9)
    check = objectives(points[None],u[None],b[None],mode)[0]
    delta = float(np.max(abs(check-criterion)))
    require(delta<TOL,"array order and objective")
    x = []
    power = leak = 0.
    for first in range(0,len(points),8):
        part = points[first:first+8]
        y,w,loss = score(part,u[None],b[None],z[None],100.,1.,mode)
        power,leak = max(power,w),max(leak,loss/np.sqrt(1.e-11))
        x.append(y)
    x = np.concatenate(x)
    require(x.shape==(len(ENDPOINTS),ORIGINAL+FRESH) and x.min()>0,"physical rates")
    y = x[:,ORIGINAL:]
    result = dict(original=x[:,:ORIGINAL].mean(axis=1).tolist(),
                  fresh=y.mean(axis=1).tolist(),first=y[:,:FRESH//2].mean(axis=1).tolist(),
                  second=y[:,FRESH//2:].mean(axis=1).tolist(),
                  mc_se=(y.std(axis=1,ddof=1)/np.sqrt(FRESH)).tolist(),
                  rank=test_rank(criterion,x,RANKED.index(selected["mixed"])),
                  distance=spacing,margin=margin,power=power,leakage=leak,objective_error=delta)
    return result,x


def reference(n,mode):
    base = load(SOURCE/"grid"/f"n{n}.json")[mode]
    fixed = load(FULL/f"rates-{n}-00.json")[mode]["methods"]["refined"]
    d = 18 if n==4 else 12
    dense = load(FULL/f"rates-{n}-{d}.json")[mode]["methods"]["grid"]
    coarse = load(FULL/f"sets-{n}-04.json")["rows"]
    return base,fixed,dense,coarse


def check_precedent(g,mode,row,scores,refs):
    base,control,dense,coarse = refs
    require(row["source"]["coarse"][0]==coarse[g]["python"][mode]["chosen"],
            "D=4 exhaustive result")
    selected = row["selection"]
    winner = row["items"][selected["base"]]
    require(np.max(abs(np.array(winner["position"])-base["continuous"][g]))<TOL,
            "original two-start solution")
    for key,prior in (("base",control),("dense",dense)):
        j = ENDPOINTS.index(selected[key])
        require(abs(row["items"][selected[key]]["stat"]-prior["stat"][g])<TOL,"objective replay")
        for metric in ("original","fresh"):
            require(abs(scores["raw"][metric][j]-prior[metric][g])<1.e-7,"physical replay")


def evaluate(n,mode,folder=None,layouts=None):
    locked = read_design(n,mode)
    for r in locked:
        require(r["selection"]==picks(r["items"]),"frozen decisions")
    refs = reference(n,mode)
    angles,gains,fields = samples(n)
    rows = []
    witness = {k+"_"+v:[] for k in ORDERS for v in WITNESS[k]}
    for g in (range(LAYOUTS) if layouts is None else layouts):
        row = locked[g]
        selected = row["selection"]
        points = np.array([row["items"][k]["position"] for k in ENDPOINTS])
        ordered = np.array([t[order(t)] for t in points])
        criterion = np.array([row["items"][k]["stat"] for k in ENDPOINTS])
        observations = {"layout":g}
        values = {}
        for label,t in zip(ORDERS,(points,ordered),strict=True):
            info,x = returns(fields[g],t,criterion,mode,angles[g],gains[g],selected)
            values[label] = x
            observations[label] = info
            for name in WITNESS[label]:
                j = ENDPOINTS.index(selected[name])
                witness[label+"_"+name].append(x[j])
        y = values["sorted"]-values["raw"]
        observations["paired_label_se"] = (
            y[:,ORIGINAL:].std(axis=1,ddof=1)/np.sqrt(FRESH)).tolist()
        check_precedent(g,mode,row,observations,refs)
        rows.append(observations)
    if folder is not None:
        require(layouts is None,"complete panel for exchange")
        write(folder/f"witness-{prefix(n,mode)}.mat",
              {name:np.array(data) for name,data in witness.items()})
    return dict(n=n,mode=mode,original=ORIGINAL,fresh=FRESH,
                endpoints=list(ENDPOINTS),ranking=list(RANKED),rows=rows)


def verify(data):
    n,mode = data["n"],data["mode"]
    known = load(HERE/f"scores-{prefix(n,mode)}.json")
    require(known["endpoints"]==data["endpoints"] and known["ranking"]==data["ranking"],
            "array names")
    for actual in data["rows"]:
        reference = known["rows"][actual["layout"]]
        for name in ORDERS:
            for key in ("original","fresh","first","second","mc_se"):
                difference = np.array(reference[name][key])-actual[name][key]
                require(np.max(abs(difference))<1.e-7,"all endpoint means")
            for key in ("test_gain","fit_gain","apparent_best_gain"):
                require(abs(reference[name]["rank"][key]-actual[name]["rank"][key])<1.e-7,
                        "cross-fit diagnostic")
        require(max(abs(np.array(reference["paired_label_se"])-actual["paired_label_se"]))<1.e-7,
                "paired label error")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--n",type=int,choices=SIZES,nargs="+",default=SIZES)
    cli.add_argument("--mode",choices=MODES,nargs="+",default=MODES)
    cli.add_argument("--layouts",nargs="+",type=int,choices=range(LAYOUTS))
    cli.add_argument("--export",type=Path)
    opt = cli.parse_args()
    if opt.export:
        require(opt.layouts is None,"use all layouts for exchange")
        exchange(opt.export)
    for n in opt.n:
        for mode in opt.mode:
            values = evaluate(n,mode,opt.export,opt.layouts)
            verify(values)
            print(n,mode,len(values["rows"]),"matched layouts")
