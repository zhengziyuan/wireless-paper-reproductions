"""Check a complete resolution or several resolutions.

Pass a compiled sets library for a fresh exhaustive search. Without it
only the released finalist placements and population counts are checked.
"""
import argparse
from pathlib import Path
from fullgrid_search import (MODES, divisions, LAYOUTS, case_file, direct_replay,
                              search, orbits, require)
from fullgrid_rates import read


def verify_group(n,d,ids,kernel,fields):
    rows = read(case_file(n,d))["rows"]
    seconds = 0.
    if kernel is None:
        for i in ids:
            direct_replay(rows[i],fields)
        return 0.,0
    changed = 0
    width = 4 if fields is None else 2
    for j in range(0,len(ids),width):
        block = ids[j:j+width]
        replay,elapsed = search(n,d,block,kernel,fields)
        seconds += elapsed
        for i,r in zip(block,replay,strict=True):
            old = rows[i]
            require(r["total"]==old["total"] and r["shapes"]==old["shapes"],
                    "enumeration counts")
            for name in ("python","matlab"):
                if name not in r:
                    continue
                same = r[name]["fields"]==old[name]["fields"]
                changed += int(not same)
                for k in MODES:
                    x,y = r[name][k],old[name][k]
                    require(abs(x["maximum"]-y["maximum"])<1.e-8,"statistical agreement")
                    if same:
                        keys = ("chosen","strict","product","exact_ties","near_ties")
                        require(all(x[p]==y[p] for p in keys),"identical frozen model")
    return seconds,changed


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n",type=int,nargs="+",choices=(4,6),default=(4,6))
    p.add_argument("--points",type=int,nargs="+")
    p.add_argument("--layouts",type=int,choices=range(LAYOUTS),nargs="+",default=list(range(LAYOUTS)))
    p.add_argument("--library",type=Path)
    p.add_argument("--fields",type=Path)
    opt = p.parse_args()
    if opt.library:
        fn = orbits.library(opt.library)
        print("Full search")
    else:
        fn = None
        print("Counts and retained finalists")
    for n in opt.n:
        for d in (opt.points or divisions(n)):
            require(d in divisions(n),"requested resolution")
            t,j = verify_group(n,d,opt.layouts,fn,opt.fields)
            print(n,d,len(opt.layouts),"layouts",round(t,3),"C seconds",j,"changed fields in full search")
