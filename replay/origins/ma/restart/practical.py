"""Run a continuous placement and its channel evaluation from the MA inputs.

The practical policies require no dense-grid result and no prior solved array.
Calling choose() by itself takes only large-scale inputs and a bank identifier.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from restart_design import (SIZES, MODES, METHODS, SCREEN, COARSE, BLIND, LAYOUTS,
    TIE, Geometry, Criterion, lattice, require, bounds, geometry, draw_bank, coarse_bank,
    select4, solve)
from restart_rates import samples, ORIGINAL
from archive import score

PRACTICAL = ("base","blind","screen1","screen4","coarse1","coarse4","mixed")


def choose(n,mode,u,b,bank_id,method="mixed"):
    """Return the winning continuous terminal and the two-start benchmark.

    u has one direction pair per user. b is the positive gain divided by
    receiver noise power. Use exactly N-1 users, 1 W and a linear K of 100.
    bank_id is a nonnegative integer, typically the layout number.
    """
    require(n in SIZES and mode in MODES and method in PRACTICAL,"panel and policy")
    require(isinstance(bank_id,int) and bank_id>=0,"integer bank identifier")
    u,b = np.asarray(u,float),np.asarray(b,float)
    require(u.shape==(n-1,2) and b.shape==(n-1,) and
            np.max(np.linalg.norm(u,axis=1))<=1.+1.e-12 and
            np.isfinite(b).all() and b.min()>0.,"angles and gains")
    box,center = bounds(n)
    shape = Geometry(n,box)
    objective = Criterion(mode,n,u,b,100.,1.)
    needed = METHODS[method]
    starts = {"compact":lattice(n,.5),"wide":lattice(n,1.6)}
    if method=="blind" or SCREEN[0] in needed:
        bank,_ = draw_bank(n,bank_id)
        if method=="blind":
            starts.update(zip(BLIND,bank[:4]-center,strict=True))
        else:
            indices = select4(bank,u,b,mode)
            starts.update(zip(SCREEN,bank[indices]-center,strict=True))
    if COARSE[0] in needed:
        _,points,groups = coarse_bank(n)
        selected = select4(points,u,b,mode,groups)
        starts.update(zip(COARSE,points[selected]-center,strict=True))
    items = {name:solve(objective,shape,starts[name],center,True,False) for name in needed}
    base = max(needed[:2],key=lambda k:items[k]["stat"])
    winner = base
    for k in needed[2:]:
        if items[k]["stat"]>items[winner]["stat"]+TIE:
            winner = k
    return items[winner],dict(selected=winner,base=base,attempts=items)


def run(n,mode,method,layouts):
    require(len(layouts)==len(set(layouts)) and len(layouts)>0 and min(layouts)>=0 and
            max(layouts)<LAYOUTS,"unique layout indices")
    U,B = geometry()
    # Freeze every placement before opening either scatter bank.
    designs = [choose(n,mode,U[g,:n-1],B[g,:n-1],g,method) for g in layouts]
    u,b,z = samples(n)
    rows = []
    for g,(best,trial) in zip(layouts,designs,strict=True):
        base = trial["attempts"][trial["base"]]
        row = dict(n=n,mode=mode,method=method,layout=g,selected=trial["selected"],
                   base=trial["base"],starts=len(trial["attempts"]),passed=int(best["passed"]),
                   stat=best["stat"],base_stat=base["stat"])
        arrays = []
        for candidate in (best,base):
            t = np.array(candidate["position"])
            arrays.extend([t,t[candidate["order"]]])
        y,_,_ = score(np.array(arrays),u[g:g+1],b[g:g+1],z[g:g+1],100.,1.,mode)
        for p,field in enumerate(("raw","sorted","base_raw","base_sorted")):
            row[field+"_original"] = float(y[p,:ORIGINAL].mean())
            row[field+"_fresh"] = float(y[p,ORIGINAL:].mean())
        rows.append(row)
    return rows


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("n",type=int,choices=SIZES)
    cli.add_argument("mode",choices=MODES)
    cli.add_argument("--method",choices=PRACTICAL,default="mixed")
    cli.add_argument("--layouts",type=int,nargs="+",choices=range(LAYOUTS),
                     default=list(range(LAYOUTS)))
    cli.add_argument("--csv",type=Path)
    opt = cli.parse_args()
    results = run(opt.n,opt.mode,opt.method,opt.layouts)
    if opt.csv:
        with opt.csv.open("x",encoding="utf-8",newline="") as stream:
            writer = csv.DictWriter(stream,list(results[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    print(opt.n,opt.mode,opt.method,len(results),"layouts")
    for field in ("stat","raw_original","raw_fresh","sorted_original","sorted_fresh"):
        x = np.array([r[field] for r in results])
        y = np.array([r["base_"+field] for r in results])
        print(field,"mean",round(x.mean(),6),"over base",round((x-y).mean(),6))
