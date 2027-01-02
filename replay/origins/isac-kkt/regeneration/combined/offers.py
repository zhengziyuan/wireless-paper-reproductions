"""Present the fresh extra and receiving controls on all compatible channels."""
import math

import report_receive as report
import transfer
from fresh_inputs import count, data, emit, initial, inputs, joined, key, need, overlay
from scope import near


def profiles(root, pool, extra, local):
    """Dynamic analogue of check_profiles. Draw counts follow the new triggers."""
    signals = report.blocks(root/"exchange", "signals", True)
    for j, ((kind, item), q, row) in enumerate(zip(pool, signals, extra+local, strict=True)):
        need(q["label"] == j and q["kind"] == kind and key(item) == key(q) == key(row),
             "offer identity")
        need(len(q["signal"]) == len(q["interference"]) == report.layout()[0][item["id"]].k,
             "user count")
        need(min(q["signal"]+q["interference"]) >= 0. and q["square"] > report.TINY
             and q["overlap"] > report.FLOOR, "valid powers")
        rate = math.fsum(math.log1p(s/(h+report.NOISE)) for s, h in
                         zip(q["signal"], q["interference"], strict=True)) / math.log(2.)
        near(rate, float(row["after_rate"]), 1.e-8)
        near(float(row["after_nmse"]), q["nmse"], 1.e-8)
        need(max(abs(q["overlap"]-float(row["after_overlap"])),
                 abs(q["guard"]-q["overlap"])) <= 2.e-6*q["overlap"], "profile agreement")
    return signals, local


def run(args, out, prior, local):
    screen = data(prior, "screen")
    grid = initial(screen)
    _, other, extra_pairs = joined(prior, "additional")
    _, here, local_pairs = joined(prior, "destination")
    pool = [("extra", r) for r in other]+[("receiving", r) for r in here]
    # The public algorithms originally used the fixed historical lengths
    # when locating data. Bind their data sources to this experiment only.
    with inputs(transfer, source=grid.__getitem__, pool=lambda _: pool):
        emit(out/"exchange", transfer.products(out))
    with inputs(report, source=grid.__getitem__,
                check_profiles=lambda root: profiles(root, pool, extra_pairs, local_pairs)):
        status, summary = report.audit(out)
    updates = report.blocks(out/"exchange", "changed")
    result = count(overlay(grid, updates))
    need(result["tests"] == status["final"], "post-exchange diagnostics")
    emit(out, {"assessment.json": status, "summary.csv": report.csv_text(summary),
               **report.plots(summary, screen/"run.json")})
    return dict(offers=len(pool), exchange=status["exchange"], **result)
