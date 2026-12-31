"""Historical SCA and MM in the actual continuous boxes for Figs. 19–20."""
from __future__ import annotations
import json
import numpy as np

from channels import HERE, load_bank, population, require
from archive import historical, pack_solution, inspect_feasible, bm
from grids import bounds
from metrics import interval


def compute(bank):
    result = {}
    for n in (4,6):
        box,center = bounds(n)
        u,b,z = population(bank,n,n-1,range(50))
        record = dict(n=n,pitch=1.6,box=box.tolist(),center=center.tolist())
        for mode in ("MRT","ZF"):
            state = historical(mode,n,u,b,100.,1.,pitch=1.6,half_sizes=box)
            inspect_feasible(state["t"],box)
            state["t"] += center
            objective = bm.stats_mrt if mode=="MRT" else bm.stats_zf
            error = np.max(abs(objective(state["t"],None,u,b,100.)-state["value"]))
            require(error<1.e-8,"translation of continuous box")
            final = pack_solution(state,u,b,z,100.,1.,mode)
            final["center_error"] = float(error)
            record[mode] = final
        result[str(n)] = record
    return result


if __name__=="__main__":
    expected = json.loads((HERE/"grid"/"continuous.json").read_bytes())
    results = compute(load_bank())
    for n,study in results.items():
        for mode in ("MRT","ZF"):
            item = study[mode]
            np.testing.assert_allclose(item["mean"],expected[n][mode]["mean"],atol=1.e-6,rtol=0.)
            print(n,mode,interval(item["mean"]))
