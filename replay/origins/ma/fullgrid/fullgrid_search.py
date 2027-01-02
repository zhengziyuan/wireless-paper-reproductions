"""Enumerate feasible MA grids by symmetry, then resolve every surviving translation.

No small-scale fading, previous local optimum, or plotted rate enters the search.
A shared C implementation scores four independent models per vector instruction.
"""
import argparse
import hashlib
import json
import math
import sys
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
STRICT = HERE.parents[2]/"strict"/"validation"/"two-timescale-ma-20261229"
if STRICT.is_dir():
    sys.path[:0] = [str(x) for x in (SOURCE,STRICT/"sets",STRICT/"lattice",
                                      STRICT/"six-antenna",STRICT/"models",STRICT)]
from channels import require
from grids import sites, objectives, TIE
import orbits
import models

MODES = ("MRT","ZF")
NOISE = 1.e-11
LAYOUTS = 50


def input_file(n,d,folder):
    return Path(folder)/f"operand-{n}-{d:02d}.mat"


def case_file(n,d,folder=HERE):
    return Path(folder)/f"sets-{n}-{d:02d}.json"


@lru_cache(maxsize=1)
def inputs():
    q = json.loads((SOURCE/"inputs"/"geometry.json").read_bytes())
    require(q["kind"]=="simulated-tts-ma","recovered layouts")
    return np.asarray(q["folded"],float)[:50],np.asarray(q["gain"],float)[:50]


def layout(n,g):
    require(n in (4,6) and 0<=g<LAYOUTS,"layout range")
    u,b = inputs()
    return u[g,:n-1],b[g,:n-1]


def divisions(n):
    require(n in (4,6),"antenna count")
    return range(3,19 if n==4 else 13)


def python_model(n,d,g):
    """Same folded directions and normalized gains as the public MA model."""
    u,b = layout(n,g)
    xx = np.linspace(-1.6,1.6,d)
    yy = np.linspace(-1.6,1.6 if n==4 else 2.4,d)
    grid = np.array([[x,y] for x in xx for y in yy])
    waves = np.exp(2j*np.pi*(grid@u.T))
    pairs = list(combinations(range(n-1),2))
    cross = np.stack([np.exp(2j*np.pi*(grid@(u[i]-u[j]))) for i,j in pairs],axis=1)
    return grid,b*NOISE,math.sqrt(100./101.),waves,cross


@lru_cache(maxsize=1)
def packet(n,d,folder):
    fields = loadmat(input_file(n,d,folder))
    out = tuple(fields[k] for k in ("grid","gains","factor","fields"))
    require([x.shape for x in out]==[(d*d,2),(50,n-1),(1,1),(d*d,n*(n-1)//2,50)],
            "MATLAB field dimensions")
    require(all(np.isfinite(x).all() for x in out),"finite fields")
    return out


def native_model(n,d,g,folder):
    grid,beta,f,w = packet(n,d,folder)
    return grid,beta[g],float(f[0,0]),w[:,:n-1,g],w[:,n-1:,g]


def spacings(n,d):
    """Exact integer comparison in tenths of a wavelength divided by D-1."""
    x,y = np.indices((d,d)).reshape(2,-1)
    width = 32 if n==4 else 40
    squared = (32*(x[:,None]-x))**2+(width*(y[:,None]-y))**2
    return squared >= (5*(d-1))**2


@lru_cache(maxsize=12)
def verification(n,d,xs,ys):
    graph,total = orbits.aperture(xs,ys,n)
    require(np.array_equal(graph,spacings(n,d)),"exact integer spacing")
    require(total>0,"feasible graph")
    return total


def check_grid(n,d,grid):
    require(d in divisions(n),"grid dimension")
    require(grid.shape==(d*d,2) and np.max(abs(grid-sites(n,d)))<2.e-14,
            "same released aperture")
    return verification(n,d,tuple(grid[::d,0].tolist()),tuple(grid[:d,1].tolist()))


def fingerprint(value):
    return hashlib.sha256((str(value.numerator)+"/"+str(value.denominator)).encode("ascii")).hexdigest()


def order(ix,d):
    a,b = min(j//d for j in ix),min(j%d for j in ix)
    return tuple(j-a*d-b for j in ix)


def relation(left,right,d):
    if left==right:
        return "same"
    if order(left,d)==order(right,d):
        return "translated"
    if order(left,d)==order([d*d-1-i for i in reversed(right)],d):
        return "inverted"
    return "other"

def decide(raw,n,d,g,mode,exact,canonical,approx=None):
    """Exact binary64 products plus the prespecified near-tie deployment."""
    candidates = {}
    require(len(canonical)>0,"shortlist")
    for j,group in enumerate(canonical):
        for entry in orbits.translated(tuple(group),d):
            require(entry not in candidates,"non-overlapping orbits")
            candidates[entry] = j
    places = sorted(candidates)
    products = [exact(ix,mode) for ix in places]
    value = max(products)
    strict = places[products.index(value)]
    tied = sum(q==value for q in products)
    # Comparing a logarithmic loss only after the exact maximum removes
    # an unstable dependence on the order of floating-point summation.
    losses = np.array([math.log2(float(value/q)) for q in products])
    tied_rows = np.flatnonzero(losses<=TIE)
    index = int(tied_rows[0])
    choice = places[index]
    objective = math.log2(float(value))
    u,b = layout(n,g)
    observed = objectives(raw[0][np.asarray(places)][None],u[None],b[None],mode)[0]
    verification_error = float(np.max(abs(observed+losses-objective)))
    require(verification_error<1.e-8,"public statistical objective")
    for ix in (choice,strict):
        p = raw[0][list(ix)]
        i,j = np.triu_indices(n,1)
        require(np.min(np.linalg.norm(p[i]-p[j],axis=1))>=.5-1.e-12,"minimum spacing")
    out = dict(strict=list(strict),chosen=list(choice),maximum=objective,
               product=fingerprint(value),exact_ties=tied,near_ties=len(tied_rows),
               cost=float(losses[index]),finalists=len(places),groups=canonical,
               error=verification_error,orbit=relation(choice,strict,d))
    if approx is not None:
        worst = max(abs(float(q)/approx[candidates[p]]-1.)
                    for q,p in zip(products,places,strict=True))
        require(worst<orbits.TOL/10,"representative numerical error")
        out["product_error"] = float(worst)
    return out


def finalists(raw,n,d,g,screen):
    count = check_grid(n,d,raw[0])
    require(screen["first"]==0 and screen["last"]==d and
            count==screen["total"]==screen["expected"],"complete enumeration")
    out = dict(fields=models.digest(models.encode(raw)),phase_error=screen["phase_error"])
    products = models.operands(raw,n,d)
    for key in MODES:
        q = screen[key]
        out[key] = decide(raw,n,d,g,key,products,q["short"],q["values"])
    return out


def pack(n,d,g,fields=None):
    first = python_model(n,d,g)
    values = {"python":first}
    if fields is not None:
        second = native_model(n,d,g,fields)
        models.close(first,second)
        values["matlab"] = second
    return values


def search(n,d,groups,kernel,fields=None):
    """Each call covers 1 to 4 models and both receivers."""
    supplied = [pack(n,d,i,fields) for i in groups]
    flat = [(g,k,v) for g,entry in zip(groups,supplied,strict=True)
            for k,v in entry.items()]
    require(1<=len(flat)<=4 and len(set(groups))==len(groups),"model vector")
    reports,duration = orbits.shortlist([x[2] for x in flat],n,d,kernel)
    first = reports[0]
    data = {g:dict(n=n,d=d,layout=g,total=first["total"],shapes=first["shapes"],
                   second_pass=first["second_pass"]) for g in groups}
    for (g,language,raw),screen in zip(flat,reports,strict=True):
        data[g][language] = finalists(raw,n,d,g,screen)
    return list(data.values()),duration


def direct_replay(record,fields=None):
    """Confirm exact finalists without a compiler if the local fields match."""
    n,d,g = [record[k] for k in ("n","d","layout")]
    for lang,raw in pack(n,d,g,fields).items():
        ref = record[lang]
        require(check_grid(n,d,raw[0])==record["total"],"independent count")
        same = models.digest(models.encode(raw))==ref["fields"]
        exact = models.operands(raw,n,d)
        for name in MODES:
            target = ref[name]
            actual = decide(raw,n,d,g,name,exact,target["groups"])
            require(abs(actual["maximum"]-target["maximum"])<1.e-8,"objective")
            if same:
                require(all(actual[k]==target[k] for k in
                    ("chosen","strict","product","near_ties","exact_ties","finalists")),
                    "exact frozen replay")
            else:
                print(lang,name,n,d,g,"floating operands changed, finalist check only")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n",type=int,choices=(4,6))
    parser.add_argument("d",type=int)
    parser.add_argument("layout",type=int,choices=range(LAYOUTS))
    parser.add_argument("--library",type=Path)
    parser.add_argument("--fields",type=Path)
    args = parser.parse_args()
    ref = json.loads(case_file(args.n,args.d).read_bytes())["rows"][args.layout]
    if args.library:
        rows,t = search(args.n,args.d,[args.layout],orbits.library(args.library),args.fields)
        fresh = rows[0]
        for name in ("python","matlab"):
            if name not in fresh:
                continue
            for key in MODES:
                x,y = fresh[name][key],ref[name][key]
                require(abs(x["maximum"]-y["maximum"])<1.e-8,"full rescan")
                if fresh[name]["fields"]==ref[name]["fields"]:
                    require(x["product"]==y["product"] and x["chosen"]==y["chosen"],
                            "frozen rescan")
        print("Full enumeration",json.dumps(fresh))
    else:
        direct_replay(ref,args.fields)
        for mode in MODES:
            r = ref["python"][mode]
            print(mode,r["chosen"],r["maximum"],"sets",ref["total"])

