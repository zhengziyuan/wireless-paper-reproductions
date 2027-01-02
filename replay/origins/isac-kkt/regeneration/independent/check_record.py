"""Fast integrity checks of the published cold-run record, without a solver run."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from .isolate import digest, files, need, TITLE_FILE, run_source
import hashlib

HERE = Path(__file__).resolve().parent
STAGES = ("independent", "inherited", "refined", "incoming", "local", "restricted", "selected")


def check(folder=HERE):
    report = json.loads((folder/"validation.json").read_bytes())
    need(report["schema"] == 1, "Validation record version")
    inputs = files()
    current = {k.as_posix(): digest(p) for k, p in inputs.items()}
    name = TITLE_FILE.as_posix()
    publication_hash = current[name]
    current[name] = hashlib.sha256(run_source(inputs[TITLE_FILE].read_bytes())).hexdigest()
    need(current == report["model"], "Model or input bytes have changed since this run")
    steps = report["steps"]
    for name, end in (("base", 450), ("target", 390), ("joint", 390)):
        rows = sorted((x for x in steps if x["phase"] == name), key=lambda x: x["first"])
        start = 0
        for item in rows:
            need(item["first"] == start < item["stop"] <= end, "Missing or repeated "+name)
            if name == "base":
                need(item["upstream"] == 0 and item["numeric_model_opened"] == 12,
                     "Primary numerical inputs")
            start = item["stop"]
        need(start == end, "Incomplete "+name)
    for stage in ("primary", "transfer", "six", "final", "scalar", "compare"):
        need(sum(row["phase"] == stage for row in steps) == 1, "Single "+stage+" pass")
    for item in steps:
        need(item["seconds"] > 0 and item["write_bytes"] > 0, "Recorded resource measurements")
        if item["phase"] not in ("base", "compare"):
            need(item["upstream"] > 0 and item["products"] > 0, "Phase input/output accounting")
    got = report["results"]
    need(got["primary"]["channels"] == 45000 and
         got["primary"]["front_transfers"] == got["transfer"]["channels"] ==
         got["scalar"]["transfer_draws"], "Primary and transfer coverage")
    for phase, population in (("six", 600), ("final", 39000)):
        record = got[phase]
        need(record["checked_exchange"] and
             record["channels"] == record["physical_selections"] == population,
             "Complex-state coverage")
    counts = {"primary": 45000, "incoming": 39000, "restricted": 600, "final": 39000}
    for group, n in counts.items():
        test = got["scalar"]["tests"][group]
        need(test["draws"] == n and test["max_regret"] >= 0., "Independent selection coverage")
    compare = report["differences"]
    need(got["compare"]["plots"] == 39 and
         sum(v.get("files", 0) for v in compare.values()) == 39, "Plot coverage")
    need(got["compare"]["changed"] == sum(v.get("changed", 0) for v in compare.values()) and
         got["compare"]["different_plots"] ==
         sum(len(v.get("byte_differences", [])) for v in compare.values()), "Difference totals")
    need(compare["primary_points"]["rows"] == compare["final_points"]["rows"] == 706,
         "Plotted coordinates")
    table = folder/"stages-30dbm.csv"
    need(digest(table) == report["stage_table_sha256"], "30 dBm evidence")
    with table.open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    need([(int(r["id"]), r["stage"]) for r in rows] ==
         [(i, name) for i in range(42, 48) for name in STAGES], "30 dBm stage order")
    need(all(int(row["draws"]) == 100 for row in rows), "30 dBm sample count")
    return {"caption_updated": publication_hash != current[name],
            "intervals_and_joins": len(steps), "model_files": len(current),
            "transfer_draws": got["scalar"]["transfer_draws"],
            "checked_local_and_selected": 2*got["final"]["channels"],
            "numerical_differences": got["compare"]["changed"],
            "different_plots": got["compare"]["different_plots"]}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
