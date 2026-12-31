"""Retain the best feasible instantaneous beam from the released comparisons.

The controls have different local optima. Reuse instantaneous CSI for
every candidate and do not consult either the plotted rates or future draws.
"""
from __future__ import annotations
import json

import numpy as np

from channels import HERE, load_bank, population, require, lattice, channel, as_pair, from_pair
from fast_fixed import suite, improve, start
from quad_beam import full_qt
from metrics import interval
from recheck import direct


def read(root,folder,key):
    return json.loads((root/folder/(key+".json")).read_bytes())


def physical(h,w,p):
    require(np.max(np.sum(abs(w)**2,axis=(1,2))-p)<1.e-9,"power feasibility")
    y = abs(h.conj().swapaxes(1,2)@w)**2
    i = np.arange(y.shape[1])
    x = y[:,i,i].copy()
    y[:,i,i] = 0.
    return np.log2(1+x/(1+y.sum(axis=2))).sum(axis=1)


def summarize(r):
    return r.reshape(50,10).mean(axis=1)


def select(h,p,options):
    arrays = np.stack(list(options.values()))
    scores = np.stack([physical(h,w,p) for w in arrays])
    winner = scores.argmax(axis=0)
    chosen = arrays[winner,np.arange(len(h))]
    value = physical(h,chosen,p)
    require(np.max(abs(value-scores.max(axis=0)))<1.e-9,"winner replay")
    require(np.min(value-scores)>=-1.e-9,"pointwise retention")
    result = dict(mean=summarize(value).tolist(),witness=as_pair(chosen[:10]),
                  selected=winner.tolist(),order=list(options),counts={},gain={})
    for j,name in enumerate(options):
        result["counts"][name] = int((winner==j).sum())
        result["gain"][name] = interval(summarize(value-scores[j]))
    return result,chosen


def compete(root,bank,key):
    source = read(root,"results",key)
    mobile = read(root,"refined",key)
    previous = read(root,"beams",key)
    joint = read(root,"beam-qt",key)
    cfg = source["setup"]
    n,m,k,p = (cfg[i] for i in ("n","m","kappa","power"))
    u,b,z = population(bank,n,m,range(50))
    h = channel(lattice(n,.5),u,b,z,k).reshape(-1,n,m)
    qt_power = np.array(source["qt"]["power"])
    directions = h/np.linalg.norm(h,axis=1,keepdims=True)
    qt_mrt = directions*np.sqrt(qt_power)[:,None,:]
    v_mrt,mrt0,log0 = suite(h,p,"mrt")
    v_opt,full0,log1 = suite(h,p,"full",v_mrt)
    qt,lower,score,info = full_qt(h,p)
    v_wf = np.sqrt(p)*start(np.sqrt(p)*h,"water")
    checks = [np.max(abs(summarize(x)-record)) for x,record in (
        (physical(h,qt_mrt,p),source["qt"]["mean"]),
        (physical(h,v_wf,p),source["fixed"]["mean"]["ZF"]),
        (mrt0,previous["MRT"]["mean"]),(full0,previous["OPT"]["mean"]),
        (score,joint["mean"]),(lower,joint["lower"]))]
    require(max(checks)<1.e-7,"previous controls")
    w,_,done,trace = improve(np.sqrt(p)*h,"power","full",qt)
    trace["start"] = "joint_QT"
    trace["converged"] = int(done.sum())
    w *= np.sqrt(p)
    mrt,tight = select(h,p,dict(support=v_mrt,amplitude=qt_mrt))
    opt,beam = select(h,p,dict(multistart=v_opt,joint_QT=qt,QT_seeded=w,MRT=tight,ZF=v_wf))
    result = dict(key=key,replay=[float(x) for x in checks],seeded=trace,MRT=mrt,OPT=opt)
    for name in ("MRT","OPT"):
        x = result[name]["mean"]
        result[name]["mobile_minus_fixed"] = {method:interval(np.subtract(mobile[method]["mean"],x))
                                              for method in ("MRT","ZF")}
    require(np.min(np.subtract(opt["mean"],mrt["mean"]))>=-1.e-9,"fixed classes")
    return result


def audit(root,bank,record):
    source = read(root,"results",record["key"])
    cfg = source["setup"]
    n,m,k,p = (cfg[i] for i in ("n","m","kappa","power"))
    u,b,z = population(bank,n,m,[0])
    h = direct(lattice(n,.5)[None],u,b,z,k)[0]
    maximum = 0.
    for name in ("MRT","OPT"):
        row = record[name]
        selected = row["selected"]
        require(len(selected)==500 and np.min(selected)>=0 and
                max(selected)<len(row["order"]),"selection labels")
        for i,key in enumerate(row["order"]):
            require(selected.count(i)==row["counts"][key],"selection frequencies")
        w = from_pair(row["witness"])
        if name=="MRT":
            alpha = (h.conj()*w).sum(axis=1)/np.sum(abs(h)**2,axis=1)
            require(np.max(abs(w-h*alpha[:,None]))<1.e-8,"MRT directions")
        error = abs(physical(h,w,p).mean()-row["mean"][0])
        require(error<1.e-7,"retained beams")
        maximum = max(maximum,float(error))
    return maximum


if __name__=="__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("key",choices=sorted(f.stem for f in (HERE/"retained").glob("*.json")))
    args = p.parse_args()
    bank = load_bank()
    result = compete(HERE,bank,args.key)
    expected = read(HERE,"retained",args.key)
    print("Witness error",audit(HERE,bank,result))
    for mode in ("MRT","OPT"):
        a,b = result[mode],expected[mode]
        np.testing.assert_allclose(a["mean"],b["mean"],atol=1.e-6,rtol=0)
        print(mode,float(np.mean(a["mean"])),a["counts"])
