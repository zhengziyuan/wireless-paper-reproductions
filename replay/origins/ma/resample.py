"""Fresh fast-fading evaluation of already committed deployment decisions."""
from __future__ import annotations
import numpy as np

from channels import population, require
from metrics import interval
from archive import score
from improve import settings, tiled


def same_layouts(source, refined, bank):
    n, m, k, p, _ = settings(source)
    out = dict(key=source["key"], fresh_draws=1000, layouts=50)
    arrays = {mode: dict(fixed=tiled(n, .5), historical=np.array(source[mode]["positions"]),
                        corrected=np.array(refined[mode]["positions"])) for mode in ("MRT", "ZF")}
    for mode in ("MRT", "ZF"):
        values = {name: [] for name in arrays[mode]}
        err = leak = 0.
        for start in range(0, 50, 5):
            u, b, z = population(bank, n, m, range(start, start+5), fresh=1000)
            for name, t in arrays[mode].items():
                r, w, v = score(t[start:start+5], u, b, z, k, p, mode)
                values[name].extend(r.mean(axis=1).tolist())
                err = max(err, w)
                leak = max(leak, v)
        old = np.array(values["historical"])
        better = np.array(values["corrected"])
        out[mode] = dict(means=values, power_error=err, leak=leak,
                         gain=interval(better-old), over_fixed=interval(better-values["fixed"]),
                         original_sampling_delta=interval(old-source[mode]["mean"]),
                         refined_sampling_delta=interval(better-refined[mode]["mean"]))
    return out


if __name__ == "__main__":
    from channels import HERE, load_bank
    from recheck import read_key
    import argparse
    import json
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("key")
    k = p.parse_args().key
    refined = json.loads((HERE/"refined"/f"{k}.json").read_bytes())
    r = same_layouts(read_key(k), refined, load_bank())
    for mode in ("MRT", "ZF"):
        print(mode, r[mode]["gain"], r[mode]["over_fixed"])
