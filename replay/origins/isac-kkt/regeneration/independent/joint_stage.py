"""Use the published joint loop and selection with freshly solved input banks."""
from __future__ import annotations

from collections import Counter
import json
import sys
from unittest.mock import patch


def piece(out, first, stop, exchanges, extended, transfers):
    from checkpoint import Bank
    from rolling import ORDER, generate, need

    need(0 <= first < stop <= len(ORDER), "Joint interval")
    updated = [p for d in transfers for p in sorted((d/"exchange").glob("after-*.mat"))]
    bank = Bank(exchanges, updated, extended)
    # The ordinary collector also accepts split directories with a results subfolder.
    generate(bank, first, stop, 140, out/"results", mat=True)
    tally = Counter()
    for i in ORDER[first:stop]:
        z = json.loads((out/"results"/f"run-{i:03d}.json").read_bytes())["report"]
        need(z["id"] == i and z["count"] == 100, "Joint result ID")
        tally.update({k: z[k] for k in ("count", "steps", "newton", "budget", "stalled", "after")})
    return dict(first=first, stop=stop, settings=stop-first, channels=tally["count"],
                steps=tally["steps"], newton=tally["newton"], budget=tally["budget"],
                stalled=tally["stalled"], residual_passes_at_1e_2=tally["after"])


def collect(out, primary, extended, parts, smoke=False):
    """Instrument the geometry check without relaxing the public tolerances."""
    import numpy as np
    from regeneration import rebuild as r

    original = r.evaluate
    gaps = {"local": {}, "selected": {}}
    rows = Counter()

    def measured(point, state, expected):
        x, diag = original(point, state, expected)
        tag = "selected" if "source" in expected else "local"
        size = len(state[0])
        rows[tag] += size
        for key in r.METRICS:
            gap = float(np.max(np.abs(diag[key]-expected[key][:size])))
            gaps[tag][key] = max(gaps[tag].get(key, 0.), gap)
        return x, diag

    ids = list(range(42, 48)) if smoke else None
    argv = ["regeneration.rebuild", "--primary", str(primary), "--extended", str(extended),
            "--check-mat", "--output", str(out)]
    for d in parts:
        argv += ["--source", str(d)]
    if ids:
        argv += ["--smoke", *map(str, ids)]
    with patch.object(r, "evaluate", measured), patch.object(sys, "argv", argv):
        r.main()
    info = r.read(out/"regeneration.json")
    expected = 600 if smoke else 39000
    r.need(rows["local"] == rows["selected"] == info["channels"] == expected, "MAT coverage")
    r.need(info["checked_exchange"] and info["physical_selections"] == expected, "MAT replay")
    info.pop("input_hashes")
    info.update(max_abs_physical_error=gaps, plots=0 if smoke else 16)
    return info
