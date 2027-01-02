"""Merge the two independent supplemental queues and reopen incoming misses."""
from functools import partial

import active_box
import exchange_loop as cycle
import inspect_angles
import report_receive as report
import settle
from scope import load, diagnostics
from fresh_inputs import (changes, count, data, initial, inputs, key, need, ordered,
                          overlay, read, rows)


def advance(grid, phase):
    status = read(phase/"assessment.json")
    for k in range(1, status["rounds"]+1):
        path = cycle.folder(phase, k)
        updates = rows(path/"updates.csv")
        info = read(path/"statistics.json")
        need(info["selected"] == len(updates) and info["round"] == k, "sparse updates")
        grid = overlay(grid, updates)
    return grid, status


def run(args, out, prior, local):
    screen = data(prior, "screen")
    base = initial(screen)
    grid, status = advance(overlay(base, changes(prior)), data(prior, "rounds"))
    need(status["pending"] == 0 or status["rounds"] == cycle.MAX_ROUNDS, "completed loop")
    need(count(grid)["tests"] == status["final"], "incoming table")
    edge = data(prior, "corners")
    raw = ordered(read(edge/"states.json"))
    boxes = ordered(read(edge/"box.json"))
    old = ordered(read(edge/"incumbents.json"))
    need([key(a) for a in raw] == [key(a) for a in old], "local corner indices")
    need([key(a) for a in active_box.unresolved(edge)] == [key(a) for a in boxes],
         "box refinement indices")
    keep = {key(q): q for q in raw}
    keep.update({key(q): q for q in boxes})

    def previous_states():
        # Original receiving controls for the 34-digit comparison of any
        # normalized near-ties deferred by the first binary64 round.
        for q in old:
            x, z = load(q)
            yield q, x, z, diagnostics(x, z), None

    with inputs(inspect_angles, states=previous_states), inputs(
            settle, source=lambda i: base[i][:], corner=lambda: list(keep.values()),
            previous=lambda: [v[:] for v in grid],
            plots=partial(report.plots, model=screen/"run.json")):
        settle.fresh(out)
    final, status = advance(grid, out)
    tests = count(final)
    summary, plot = rows(out/"summary.csv"), rows(out/"coordinates.csv")
    need(tests["tests"] == status["combined"] and
         tests["draws"]-tests["tests"]["clear"] == status["failed"], "terminal tests")
    referenced = {int(q["id"]) for q in plot}
    need(len(summary) == len(base) and referenced and referenced <= set(range(len(base))),
         "all settings evaluated, valid references in figures")
    return dict(rounds=status["rounds"], accepted=sum(z["selected"] for z in status["steps"]),
                distinct_changes=status["distinct_changes"],
                decimal_promotions=sum(z["work"].get("decimal_promotions", 0) for z in status["steps"]),
                utility_up=status["versus_initial"],
                rate_down=sum(int(q["rate_down"]) for q in summary),
                nmse_up=sum(int(q["nmse_up"]) for q in summary),
                coordinates=len(plot), plotted_settings=len(referenced),
                charts=len(list((out/"charts").glob("*.svg"))), **tests)
