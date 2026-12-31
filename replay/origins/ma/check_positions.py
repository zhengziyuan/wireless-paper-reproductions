"""Re-evaluate location-error and actuator-error experiments from arrays."""
from __future__ import annotations

import json
import numpy as np

from archive import region, inspect_feasible
from channels import population, require, HERE, load_bank
from accelerate import Criterion
from measurement import read_rows
from sensitivity import MAX_JITTER, displacement, violations
from recheck import direct, scalar_rates
from metrics import interval


def offset(bank, n, unit, amplitude):
    """Direct polar perturbation check with independent direction assembly."""
    m = n-1
    radius = (1e7/np.asarray(bank["gain"])[:50,:m])**(1/2.8)
    xy = np.asarray(bank["xy"])[:50,:m]
    x = abs(xy[:,:,0])*radius + unit[:,:,0]*amplitude
    y = xy[:,:,1]*radius + unit[:,:,1]*amplitude
    z = np.asarray(bank["folded"])[:50,:m,1]*radius + unit[:,:,2]*amplitude
    r = np.sqrt(x*x+y*y+z*z)
    return np.stack([y/r,abs(z)/r],axis=-1), 1e7/r**2.8


def audit_positions(root, n, bank):
    key = "p-100-30" if n == 6 else "k-4-40"
    old = json.loads((root/"results"/(key+".json")).read_bytes())
    refined = json.loads((root/"refined"/(key+".json")).read_bytes())
    data = json.loads((root/"drift.json").read_bytes())["rows"]
    [new] = [q for q in data if q["key"] == key]
    u,b,z = population(bank,n,n-1,range(50))
    unit,delta = displacement(n,50)
    observations = read_rows(root,n)
    worst = objective = 0.
    samples = 0
    margin = .5+2*np.sqrt(2)*MAX_JITTER
    box = region(n,2.)

    def compare(t, v, g, field, label, reference):
        nonlocal worst, samples
        x = scalar_rates(direct(t,v,g,field,100.),1.)[label]
        measured = interval(x.mean(axis=1))
        samples += x.size
        worst = max(worst, *(abs(measured[k]-reference[k]) for k in ("mean","se")))
        return x.mean(axis=1)

    for mode in ("MRT","ZF"):
        baseline = np.array(old[mode]["positions"])
        reference = np.array(old[mode]["mean"])
        commands = dict(nominal=np.array(refined[mode]["positions"]),
                        guarded=np.array(new[mode]["positions"]))
        inspect_feasible(commands["guarded"],box-MAX_JITTER,margin,1e-8)
        for index,row in enumerate(observations):
            user, jitter = index/50., index/1000.
            require(row["user"]==user and row["antenna"]==jitter, "abscissa")
            measured = row[mode]
            req = new[mode]["rows"][index]
            v,g = offset(bank,n,unit,user)
            field = z*np.sqrt(g[:,None,None,:]/b[:,None,None,:])
            t = np.array(measured["commands"]) if index else baseline
            inspect_feasible(t,box)
            if index:
                require(max(measured["final"])<5e-5 and min(measured["first"])>=1 and
                        max(measured["primal"],measured["support"])<=1, "accepted design")
                target = [Criterion(mode,n,v[i],g[i],100.,1.)(t[i])[0] for i in range(50)]
                objective = max(objective,float(abs(np.subtract(target,measured["objective"])).max()))
            disturbed = baseline+jitter*delta
            require(violations(disturbed,box)==measured["violation"],"historical violations")
            for name,x in (("user",t), ("antenna",disturbed)):
                gains = compare(x,u,b,z,mode,measured[name])-reference
                q = interval(gains)
                worst = max(worst, *(abs(q[k]-measured[name+"_gain"][k]) for k in ("mean","se")))
            for kind, nominal in commands.items():
                actual = nominal+jitter*delta
                require(violations(actual,box)==req[kind]["violation"],"shifted violations")
                compare(nominal,v,g,field,mode,req[kind]["user"])
                compare(actual,u,b,z,mode,req[kind]["antenna"])
    require(worst<1e-7 and objective<1e-8 and samples==306000, "position verification")
    return dict(n=n, samples=samples, physical_error=worst, objective_error=objective)


if __name__=="__main__":
    for size in (4,6):
        print(audit_positions(HERE,size,load_bank()))
