"""Direct check of the surviving correlation-driver slice.

Use its own 1.5 wavelength pitch and window, 15 dB and layouts 26 to 50.
Run the fixed 600 ZF sweeps and record all ten versus the last draw.
"""
from __future__ import annotations

import json
import numpy as np

from channels import load_bank, population, HERE, require
from archive import historical
from metrics import converge


def variant(bank):
    u,b,z = population(bank,6,5,range(25,50))
    k = 10.**1.5
    state = historical("ZF",6,u,b,k,1.,1.5,1.5,600)
    trace = converge(state,u,b,z,k,1.,"ZF",True)
    result = {}
    for kernel in ("bessel","sinc"):
        values = trace["curves"][kernel]
        gap = np.array(values["last"])-values["mean"]
        result[kernel] = dict(last_minus_all=float(gap[-1]), peak=float(abs(gap[1:]).max()),
                              rms=float(np.sqrt(np.mean(gap[1:]**2))))
    return dict(trace=trace, bias=result, layouts=25, first=26, last=50,
                draws=10, kappa=k, aperture=1.5, pitch=1.5, sweeps=600)


if __name__ == "__main__":
    q = variant(load_bank())
    saved = json.loads((HERE/"variant.json").read_bytes())
    for key in ("iid","bessel","sinc"):
        for series in ("mean","last"):
            v = np.asarray(q["trace"]["curves"][key][series])
            w = saved["trace"]["curves"][key][series]
            require(max(abs(v-w))<1e-6, "correlation variant")
    print(q["bias"])
