"""Fast check of the released comparison and all sparse numerical updates."""

import start
from compare import release_link, continuation
from catalog import (axes, csv_rows, digest, fingerprint, HERE, index, need,
                     read, sources, stamp)
from walk import replay


def verify():
    expected = read(HERE/"validation.json")
    base, workers = sources()
    checked = expected["source"]
    need(expected["schema"] == 1 and expected["established"] == release_link(), "upstream")
    need(checked["model"] == stamp(base) and checked["files"] == len(base)
         and checked["workers"] == stamp(workers) and all(
             digest(HERE/k) == v for k, v in checked["methods"].items()), "source versions")
    stages = {k: [] for k in start.ROUTINES}
    for q in expected["stages"]:
        need(q["exclusion_test"] and 0 < q["read_files"] <= q["admitted"]
             and q["files"] and q["seconds"] > 0., "audit receipt")
        stages[q["stage"]].append(q["result"])
    need(all(stages.values()) and len({a["receipt"] for a in expected["stages"]})
         == len(expected["stages"]), "all steps distinct")
    start_result, = stages["screen"]
    for name in ("additional", "destination"):
        cursor = 0
        for q in stages[name]:
            need(q["first"] == cursor and q["stop"]-cursor == q["pairs"] > 0, "contiguous run")
            cursor = q["stop"]
        need(cursor == start_result[name], "all triggered pairs")
    table = index()
    need(fingerprint(table) == expected["comparison"], "reference outputs")
    sample = {}
    decisions = replay(table, sample)
    data, step = continuation(read(table["screen/run.json"][0]), sample)
    need(step == expected["continuation"] and
         (HERE/"validation-30dbm.csv").read_bytes() == data, "paired 30 dBm table")
    need(decisions == expected["decisions"], "adoption replay")
    info = axes(read(table["screen/run.json"][0]), csv_rows(table["merge/summary.csv"][0]),
                csv_rows(table["merge/coordinates.csv"][0]))
    points = expected["plots"]
    need(info["points"] == points["points"] == 706 and
         info["settings"] == points["settings"] == 318 and
         points["checked_cells"] == 6*points["points"] and
         points["max_physical_delta"] < 1.e-8, "all axes and error bars")
    terminal, = stages["merge"]
    physical, = stages["physical"]
    need(terminal["tests"] == decisions["tests"] == physical["tests"]
         and terminal["charts"] == 16 and terminal["coordinates"] == points["points"]
         and terminal["distinct_changes"] == decisions["distinct"]
         and sum(physical["origins"].values()) == physical["draws"] == 39000
         and not physical["classification_changes"] and
         max(physical["feasibility"].values()) < 1.e-9 and
         max(physical["maximum"][k] for k in ("rate", "utility", "nmse", "summary")) < 1.e-8,
         "campaign and physical summary")
    return dict(axes=info["points"], displayed_settings=info["settings"], **decisions)


if __name__ == "__main__":
    result = verify()
    print("Checked the existing data and evidence. No numerical search was run.")
    print(result)
