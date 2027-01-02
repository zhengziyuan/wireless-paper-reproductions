"""Build deterministic schedule certificates or check the published tables."""
from pathlib import Path
from collections import Counter
import argparse
import csv
import hashlib
import io
import json

from echo_cells import need, scene, RUNS, HOME, math, np
from exact_geometry import D, ONE, replay_exact, same_power
from integer_screen import screen
from star_grid import blocks, retention, Star, chains, roots
from disk_step import finish
from spectral_tail import upper

# Each pair is (bound requested, expressed in tenths; relative root order).
# They select effort only. Neither the MIS solution nor the paired electronic
# score is read to prune any schedule.
REFINE = {
    (15, 0): ((860, 12),),
    (16, 2): ((896, 32),),
    (16, 3): ((870, 12),),
    (16, 4): ((870, 9),),
}


def reduce_grid(angles, order, stops, penalty, goal, calls):
    """Bound an entire assignment, keeping the easier cap if it suffices."""
    k = len(angles)
    f = k * retention(k, order)
    threshold = goal * f // D
    star = Star(angles, order, stops)
    coeff = roots(angles, order)
    peak = 0
    for b in blocks(k, order, 512):
        cap = star.caps(b) - penalty//k
        calls["angle_points"] += len(b)
        hot = np.flatnonzero(cap > threshold)
        if len(hot):
            calls["disk_points"] += len(hot)
            cap[hot] = np.minimum(cap[hot], finish(stops, coeff, b[hot], 10))
        for rounds in (48, 192):
            ids = np.flatnonzero(cap > threshold)
            if len(ids):
                calls[f"factor_{rounds}"] += len(ids)
                for start in range(0, len(ids), 24):
                    use = ids[start:start+24]
                    bound = upper(coeff, stops, b[use], rounds)
                    cap[use] = np.minimum(cap[use], bound)
        peak = max(peak, int(cap.max()))
    # Round out to tenths when a more expensive proof is needed. If a
    # request is missed, retain a valid looser limit instead of clipping.
    if peak <= threshold:
        return goal
    calls["looser"] += 1
    high = -(-10*peak//f)
    return -(-high*D//10)


def families():
    yield 15, 0
    for j in range(6):
        yield 16, j


def prove(figure, point):
    angles = scene(figure, point)[0]
    k = len(angles)
    if k == 1:
        return dict(figure=figure, point=point, count=9, tested=0,
                    calls={"coherent": 1}, limit=100*D, record=None, witness=None)
    peak = 0
    record = hashlib.sha256()
    seen, total = 0, 0
    calls = Counter()
    strategy = REFINE.get((figure, point), ())
    for stops, perms, limits, penalties in screen(angles):
        repeat = 1 + int(tuple(stops) != tuple(8 - stops[::-1]))
        schedules = stops[np.argsort(perms, axis=1)]
        for s, limit, penalty in zip(schedules, limits.tolist(), penalties.tolist(), strict=True):
            total += repeat
            seen += 1
            initial = limit
            calls["exterior"] += 1
            if k == 2:
                calls["chain"] += 1
                limit = min(limit, chains(angles, s))
            for cut, order in strategy:
                goal = -(-cut*D//10)
                if limit > goal:
                    calls[f"grid_{order}"] += 1
                    limit = min(limit, reduce_grid(angles, order, s, penalty, goal, calls))
            limit = min(100*D, limit)
            need(0 < limit <= 100*D, "support")
            if limit > peak:
                peak = limit
                witness = dict(target_stops=s.tolist(), exterior=initial, penalty=penalty)
            record.update(bytes(s.tolist()) + limit.to_bytes(4, "big"))
    need(total == math.perm(9, k), "schedule coverage")
    return dict(figure=figure, point=point, count=total, tested=seen, calls=dict(calls),
                limit=peak, record=record.hexdigest(), witness=witness)


def print_decimal(n, digits):
    need(type(n) is int and n >= 0, "nonnegative label")
    a, b = divmod(n, 10**digits)
    return f"{a}.{b:0{digits}d}"


def records(seals):
    need(len(seals) == 7, "seven direction families")
    for (f, j), seal in zip(families(), seals, strict=True):
        need((f, j) == (seal["figure"], seal["point"]), "figure order")
        angles = scene(f, j)[0]
        k = len(angles)
        peak = seal["limit"]
        need(seal["count"] == math.perm(9, k) and 0 < peak <= 100*D, "family limit")
        if k > 1:
            need(seal["calls"]["exterior"] == seal["tested"] and
                 seal["count"] <= 2*seal["tested"] <= 2*seal["count"] and
                 len(seal["record"]) == 64, "screen count")
        shared = same_power(angles)
        u = (ONE*peak)/D
        for n in range(6) if f == 15 else (j,):
            _, dbm = scene(f, n)
            for run in RUNS:
                eta, feasible = replay_exact(run, f, n)
                weak = shared * eta
                repeated = weak/(1+weak)
                distinct = u.square().square()*eta
                high = max(repeated.upper(10**9), distinct.upper(10**9))
                low = feasible.lower(10**9)
                yield dict(figure=f, point=n, targets=k, dBm=dbm, coefficient=run,
                           eta_lower=print_decimal(eta.lower(10**18),18),
                           eta_upper=print_decimal(eta.upper(10**18),18),
                           injections=seal["count"],
                           avg_amplitude_upper=print_decimal(u.upper(10**9),9),
                           coherent_upper=print_decimal((eta*10**8).upper(10**9),9),
                           shared_upper=print_decimal(repeated.upper(10**9),9),
                           distinct_upper=print_decimal(distinct.upper(10**9),9),
                           mis_upper=print_decimal(high,9),
                           ris2_lower=print_decimal(low,9),
                           ris2_above_all_mis=int(low > high))


def transfer(seals):
    from sphere_transfer import evaluate
    for (f,j), seal in zip(families(), seals, strict=True):
        u = (ONE*seal["limit"])/D
        for point in range(6) if f==15 else (j,):
            angles, dbm = scene(f,point)
            for run in RUNS:
                for mode in ("phase","spread"):
                    eps, amplitude, same, apart, feasible = evaluate(run,f,point,mode,u)
                    high = max(same.upper(10**9),apart.upper(10**9))
                    low = feasible.lower(10**9)
                    yield dict(figure=f, point=point, targets=len(angles), dBm=dbm,
                        coefficient=run, density=mode, eps_mean_upper=print_decimal(eps.upper(10**9),9),
                        avg_amplitude_upper=print_decimal(amplitude.upper(10**9),9),
                        shared_upper=print_decimal(same.upper(10**9),9),
                        distinct_upper=print_decimal(apart.upper(10**9),9),
                        mis_upper=print_decimal(high,9), ris2_lower=print_decimal(low,9),
                        ris2_above_all_mis=int(low>high))


def render(seals):
    data = list(records(seals))
    need(len(data) == 24, "all configurations and gains")
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    extra = list(transfer(seals))
    need(len(extra) == 48, "48 spherical checks")
    other = io.StringIO()
    report = csv.DictWriter(other, fieldnames=list(extra[0]), lineterminator="\n")
    report.writeheader()
    report.writerows(extra)
    return {"ceilings.csv":stream.getvalue().encode(), "nearby.csv":other.getvalue().encode(),
            "directions.json":(json.dumps(seals, indent=2, sort_keys=True)+"\n").encode()}


def run(mode, output=None):
    if mode == "check":
        seals = json.loads((HOME/"directions.json").read_bytes())
    else:
        seals = [prove(f, j) for f, j in families()]
    data = render(seals)
    if mode == "make":
        need(output is not None, "supply a new output directory")
        output.mkdir(parents=True)
        for key, content in data.items():
            with (output/key).open("xb") as handle:
                handle.write(content)
    else:
        need(mode in ("check", "replay") and output is None, "check or replay")
        for key, content in data.items():
            need(content == (HOME/key).read_bytes().replace(b"\r\n", b"\n"), key)
    report = dict(mode=mode, tables={k:hashlib.sha256(v).hexdigest() for k,v in data.items()})
    report["offline"] = len(seals)
    if mode != "make":
        from spot_check import tests
        report["tests"] = tests()
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("check", "make", "replay"), nargs="?", default="check")
    cli.add_argument("directory", type=Path, nargs="?")
    args = cli.parse_args()
    print(json.dumps(run(args.mode, args.directory), sort_keys=True))
