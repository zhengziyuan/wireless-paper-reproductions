"""Dimensional and timing sensitivity of the error experiments.

Keep nominal commands fixed. Interpreting a displacement fraction as meters
is deliberate in this check. Neither this slip nor stale fast beams enter
the paper-setting comparison.
"""
from __future__ import annotations
import json
import numpy as np

from channels import HERE, require, load_bank, population
from archive import region
from measurement import read_rows
from metrics import interval
from sensitivity import displacement, violations
from check_positions import offset
from recheck import direct

WAVELENGTH = .05


def precoder(H,mode):
    if mode=="MRT":
        w = H/np.linalg.norm(H,axis=(-2,-1),keepdims=True)
    else:
        gram = H.conj().swapaxes(-1,-2)@H
        v = H@np.linalg.inv(gram)
        w = v/(np.linalg.norm(v,axis=-2,keepdims=True)*np.sqrt(H.shape[-1]))
    require(np.max(abs(np.sum(abs(w)**2,axis=(-2,-1))-1))<1.e-9,"instantaneous power")
    return w


def evaluate(H,W):
    y = abs(H.conj().swapaxes(-1,-2)@W)**2
    i = np.arange(y.shape[-1])
    x = y[:,:,i,i].copy()
    y[:,:,i,i] = 0.
    return np.log2(1+x/(1+y.sum(axis=-1))).sum(axis=-1).mean(axis=1)


def check(root,bank,n):
    key = "p-100-30" if n==6 else "k-4-40"
    data = json.loads((root/"results"/(key+".json")).read_bytes())
    obs = read_rows(root,n)
    box = region(n,2.)
    u,b,z = population(bank,n,n-1,range(50))
    unit,jitter = displacement(n,50)
    results = dict(n=n,wavelength=WAVELENGTH)
    for mode in ("MRT","ZF"):
        t = np.asarray(data[mode]["positions"])
        nominal = direct(t,u,b,z,100.)
        initial = precoder(nominal,mode)
        base = evaluate(nominal,initial)
        require(max(abs(base-data[mode]["mean"]))<1.e-7,"nominal commands")
        rows = []
        for i in range(51):
            p,d = i/50.,i/1000.
            v,g = offset(bank,n,unit,p)
            changed = z*np.sqrt(g[:,None,None,:]/b[:,None,None,:])
            moved = direct(t,v,g,changed,100.)
            intended = t+jitter*d
            scaled = t+jitter*(d/WAVELENGTH)
            actuator = direct(intended,u,b,z,100.)
            wrong = direct(scaled,u,b,z,100.)
            uangle = np.max(abs(t@(v-u).swapaxes(1,2)))*2*np.pi
            aangle = np.max(abs((intended-t)@u.swapaxes(1,2)))*2*np.pi
            ub = 2*np.pi*np.linalg.norm(box)*2*np.sqrt(3)*p/50.
            ab = 2*np.pi*np.sqrt(2)*d
            require(uangle<=ub+1.e-10 and aangle<=ab+1.e-10,"phase dimensions")
            row = dict(index=i, user_m=p, actuator_lambda=d, actuator_m=d*WAVELENGTH,
                       largest_phase=[float(uangle),float(aangle)], bounds=[float(ub),float(ab)],
                       alternate_violations=violations(scaled,box)[0])
            for label,H in (("user",moved),("actuator",actuator),("misread",wrong)):
                new = evaluate(H,precoder(H,mode))
                stale = evaluate(H,initial)
                row[label] = dict(updated=interval(new),stale=interval(stale),
                                  difference=interval(stale-new))
                if label=="actuator":
                    require(abs(new.mean()-obs[i][mode]["antenna"]["mean"])<1.e-7,
                            "actuation protocol")
                if i==0:
                    require(max(abs(new-base))<1.e-7 and max(abs(stale-base))<1.e-7,
                            "identical unperturbed rates")
            rows.append(row)
        results[mode] = rows
    return results


if __name__=="__main__":
    for n in (4,6):
        result = check(HERE,load_bank(),n)
        for mode in ("MRT","ZF"):
            print(n,mode,result[mode][-1])
