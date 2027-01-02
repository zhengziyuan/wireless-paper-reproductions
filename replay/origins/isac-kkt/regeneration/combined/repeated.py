"""Re-optimize incoming proposals and repeat the finite comparison."""
from functools import partial
import exchange_loop as cycle
import report_receive as report
import summary_rounds as results

from fresh_inputs import (candidates, changes, count, data, emit, initial,
                          inputs, key, need, ordered, read, rows)


def review_round(k, root):
    """Reconcile new Python updates without assuming an archived MATLAB check."""
    folder = cycle.folder(root, k)
    info = read(folder/"statistics.json")
    steps = ordered(rows(folder/"updates.csv"))
    tasks = cycle.shortlist(k, root)
    solved = rows(folder/"probes.csv")
    need(info["round"] == k and len(steps) == info["selected"]
         and len(tasks) == info["scheduled"] == len(solved), "round labels")
    need([key(x) for x in solved] == [key(x) for x in tasks], "draw ordering")
    moved = sum(a["id"] != a["origin"] for a in steps)
    need(moved == info["work"]["foreign"] and
         len(cycle.shortlist(k+1, root)) == info["next"], "next transfer list")
    return dict(round=k, local=len(tasks), accepted=len(steps), transfers=moved,
                material=sum(float(q["change_utility"]) > cycle.MATERIAL for q in steps),
                starts=sum(int(q["starts"]) for q in solved),
                steps=sum(int(q["steps"]) for q in solved),
                offers=info["work"]["eligible"], admitted=info["work"]["admitted"],
                need_work=info["next"], unresolved=info["remaining"])


def run(args, out, prior, local):
    screen = data(prior, "screen")
    exchange = data(prior, "exchange")
    grid = initial(screen)
    controls = candidates(prior)
    eligible = [q for q in changes(prior) if cycle.first_offer(q)]
    need(eligible, "no incoming queue. Skip repeated transfers for this experiment")
    previous = cycle.shortlist

    def tasks(k, root):
        # The first queue also admits extra local candidates. Subsequent
        # rounds recheck newly transferred solutions only.
        return eligible if k == 1 else previous(k, root)

    # The trust-region solver, candidate ordering, diagnostics and stopping
    # rules come from the original routines. Only input providers change.
    with inputs(cycle, HERE=exchange, pool=lambda _: controls,
                source=lambda i: grid[i][:], shortlist=tasks):
        cycle.perform(out, cycle.MAX_ROUNDS)
        last = len(list(out.glob("round-*")))
        with inputs(results, HERE=exchange, source=lambda i: grid[i][:], audit_step=review_round,
                    plots=partial(report.plots, model=screen/"run.json")):
            artifacts = results.products(last, out)
        emit(out, artifacts)
        final = count(cycle.ranks(last+1, out))
    status = artifacts["assessment.json"]
    need(final["tests"] == status["final"], "round diagnostics")
    accepted = sum(int(q["accepted"]) for q in rows(out/"rounds.csv"))
    return dict(initial=len(eligible), incoming=sum(q["id"] != q["origin"] for q in eligible),
                solved=status["rechecked"], accepted=accepted, rounds=last,
                pending=status["pending"], **final)
