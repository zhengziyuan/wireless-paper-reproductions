"""Figure 4, independent AP-AO solves and reuse at a new GT interference cap."""
import math

PARAMETER = "Aggregate GT interference limit"
UNIT = "noise power ratio (linear)"
DEFAULTS = (0.01, 0.015, 0.02)
BOUNDS = (0.01, 0.12)
METRIC = "Minimum SINR"
SCORE_UNIT = "linear"
METHODS = ("AP-AO",)

_FIXED = dict(power=50., cells=25, leo_db=20., ground_db=10., single=0., signed=True)
_PRICE = 2e-7
_MAX_W = 50.
_POWER_EPS = 1e-8
_GT_EPS = 1e-10
_AUDIT = 1e-6


def _need(ok, why):
    if not ok:
        raise ValueError(why)


def _number(x):
    return type(x) in (float, int) and math.isfinite(x)


def _inputs(values):
    _need(1 <= len(values) <= 5 and all(_number(x) and BOUNDS[0] <= x <= BOUNDS[1]
                                      for x in values), "GT limits")
    _need(list(values) == sorted(set(values)), "strictly increasing limits")


def _factor(target, gt, watts):
    # Reduce transmit power only when needed. Never divide by zero leakage.
    k = 1.
    if gt > target:
        k = target / gt
    if max(watts) > _MAX_W:
        k = min(k, _MAX_W / max(watts))
    return k if k == 1. else k * (1. - 1e-12)


def _resources(watts, gt, cap):
    _need(all(0 <= p <= _MAX_W + _POWER_EPS for p in watts)
          and 0 <= gt <= cap + _GT_EPS, "satellite power or aggregate GT limit")


def compute(values, *, starts=3):
    """Run all fresh optimizations before exposing any other setting's controls."""
    from dataclasses import replace
    import numpy as np
    from solve_one import path_to

    path_to("coop/propagation")
    from wave_solve import codes, SEEDS
    from propagate import fields
    from geometry import NOISE
    from moments import Channel, norm2
    from angles import adaptive
    from experiment import multistart
    from power import Problem, solve, TOL
    from wave_prices import certify
    from replay import independent

    _inputs(values)
    _need(type(starts) is int and starts in (3, 9), "predefined AP-AO budgets")
    group, index, cfg = codes()[35]
    _need((group, index, SEEDS, TOL) == ("multi", 35, 3, _PRICE)
          and cfg.fields() == dict(_FIXED, limit=.01), "Figure 4 reference input")
    evidence = dict(figure=4, profile="sphere", fixed=_FIXED.copy(), starts=starts,
                    noise_W=float(NOISE), failed_retunings=0)

    def price(state):
        p = Problem(state)
        return certify(p, solve(p))

    def measured(source, kind, state, beam):
        s, d, power, gt = state.active(beam)
        _need(np.all(s > 0.) and np.all(d >= state.offset), "positive signal and noise")
        _resources(power, gt, state.ch.cfg.limit)
        return dict(source=source, kind=kind, per_user=(s/d).tolist(),
                    power=power.tolist(), gt=float(gt)), s, d

    def endpoint(source, kind, state, sol, angles=None):
        pt, s, d = measured(source, kind, state, sol["v"])
        coeff = norm2(sol["v"])
        # Re-form the phasors from the angles that a reader actually receives.
        ch = state.ch
        phase = ch.default if angles is None else np.exp(1j * np.asarray(angles))
        decoded = ch.moments(phase)
        ratios, upper, watts, gt, _ = independent(
            decoded, sol["t"]/decoded.offset, sol["rho"], coeff, "AP-AO")
        err = float(max(max(abs(ratios-sol["sinr"])), abs(min(ratios)-sol["value"]),
                        abs(upper-sol["upper"]), max(abs(watts-sol["power"])),
                        abs(gt-sol["gt"]), max(abs(ratios-pt["per_user"]))))
        _resources(watts, gt, ch.cfg.limit)
        gap = (upper-min(ratios))/max(1., upper)
        _need(err < _AUDIT and abs(gap-sol["gap"]) < 1e-7
              and upper >= min(ratios)-1e-8 and np.all(np.isfinite(ratios))
              and max(abs(sol["sinr"]-pt["per_user"])) < 1e-10
              and min(sol["sinr"]) == sol["value"], "dense AP replay")
        pt["per_user"] = sol["sinr"].tolist()
        pt.update(signal=s.tolist(), denominator=d.tolist(), coeff=coeff.tolist(),
                  t=sol["t"].tolist(), rho=sol["rho"].tolist(), dense_error=err,
                  upper=float(sol["upper"]), gap=float(sol["gap"]),
                  certified=bool(sol["certified"]), steps=int(sol["steps"]),
                  lp=int(sol["lp"]), status=int(sol["solver_status"]))
        if "price_correction" in sol:
            corr = sol["price_correction"]
            pt["correction"] = {k: (int(v) if k in ("rounds", "lp_status") else float(v))
                                for k, v in corr.items()}
        return pt

    def fresh(x):
        current = replace(cfg, limit=x)
        raw, rotation = fields(current, "sphere")
        ch = Channel(current, False, raw)
        direct = Channel(current, True, raw)
        start = Channel(current, False, dict(raw, r=raw["r"]*rotation))
        base = direct.moments(direct.default)
        init = price(base)
        extras = []

        def attempt(p):
            sol, phase, meta = adaptive(ch, init, p*rotation)
            extras.append(dict(end_gap=float(sol["gap"]),
                               end_angle_grad=float(meta["endpoint_phase_gradient"]),
                               converged=bool(meta["converged"])))
            return sol, phase, meta

        sol, phase, meta = multistart(attempt, start, starts)
        state = ch.moments(phase)
        sol = certify(Problem(state), sol)
        angles = np.angle(phase).tolist()
        own = endpoint(x, "fresh", state, sol, angles)
        details = dict(per_user=own["per_user"].copy(), phase_rad=angles,
                       offset=state.offset.tolist(), winner=meta["winner"],
                       trials=[dict(a, **b) for a, b in zip(meta["trials"], extras)],
                       no_ris=endpoint(x, "no_ris", base, init),
                       no_ris_offset=base.offset.tolist(), choices=[own])
        return ch, phase, sol["v"], details

    rows = []
    bank = {}
    failures = (FloatingPointError, ZeroDivisionError, np.linalg.LinAlgError, ValueError)
    with np.errstate(divide="raise", invalid="raise", over="raise"):
        for x in values:
            try:
                bank[x] = fresh(x)
            except failures as exc:
                raise ValueError(f"fresh AP-AO or AP-NoRIS failed at {x}") from exc
        for x in values:
            ch, _, _, details = bank[x]
            choices = details["choices"]
            own = choices[0]
            for y in values:
                if x == y:
                    continue
                _, phase, beam, source = bank[y]
                previous = source["choices"][0]
                state = ch.moments(phase)
                factor = _factor(x, previous["gt"], previous["power"])
                held, _, _ = measured(y, "held", state, np.sqrt(factor)*beam)
                choices.append(dict(held, factor=factor))
                try:
                    new = price(state)
                except failures as exc:
                    # Keep the separate measured held beam. A failed solver is
                    # never credited with a score. Replay errors remain fatal.
                    evidence["failed_retunings"] += 1
                    choices.append(dict(source=y, kind="retuned", error=type(exc).__name__))
                else:
                    choices.append(endpoint(y, "retuned", state, new, source["phase_rad"]))
            winner = max((p for p in choices if "error" not in p),
                         key=lambda p: min(p["per_user"]))
            score = min(winner["per_user"])
            details.update(selected=winner["kind"], best_per_user=winner["per_user"].copy(),
                           margin_over_fresh_upper=score-own["upper"])
            rows.append(dict(x=x, method=METHODS[0], direct=min(own["per_user"]),
                             best=score, origins=[winner["source"]], details=details))
    payload = dict(rows=rows, evidence=evidence)
    validate(values, payload)
    return payload


# The scalar checks below use no solver code and no input files.
def _keys(r, names):
    _need(type(r) is dict and set(r) == set(names.split()), "fields " + names)


def _vec(v, n, low=0.):
    _need(type(v) is list and len(v) == n and all(_number(t) and t >= low for t in v),
          "vector dimension, sign or finiteness")


def _same(x, y):
    _need(_number(x) and _number(y) and math.isclose(x, y, abs_tol=2e-11, rel_tol=2e-10),
          "inconsistent scalar")


def _int(v, low=0, high=None):
    _need(type(v) is int and v >= low and (high is None or v <= high), "integer or budget")


def _gap(value, upper, gap):
    _need(_number(upper) and upper >= value-1e-8 and upper > 0., "fixed-phase upper")
    _same(gap, (upper-value)/max(1., upper))


def _point(p, cap, source, kind):
    _need(type(p) is dict and _number(p.get("source")) and p["source"] == source
          and p.get("kind") == kind, "wrong origin or control type")
    _vec(p["per_user"], 6)
    _vec(p["power"], 3)
    _need(_number(p["gt"]) and min(p["per_user"]) > 0., "GT or SINR")
    _resources(p["power"], p["gt"], cap)


def _ap(p, cap, source, kind, offset):
    keys = ("source kind per_user power gt signal denominator coeff t rho dense_error "
            "upper gap certified steps lp status")
    _keys(p, keys + (" correction" if "correction" in p else ""))
    _point(p, cap, source, kind)
    _vec(offset, 6, 1.)
    _vec(p["signal"], 6)
    _vec(p["denominator"], 6, 1.)
    _vec(p["t"], 6)
    _vec(p["rho"], 4)
    _same(sum(p["t"]), 1.)
    _same(sum(p["rho"]), 1.)
    _need(type(p["coeff"]) is list and len(p["coeff"]) == 3, "three satellite rows")
    for coeff, power in zip(p["coeff"], p["power"]):
        _vec(coeff, 6)
        _same(sum(coeff), power)
    loads = [p["gt"]/cap] + [w/_MAX_W for w in p["power"]]
    _same(max(loads), 1.)
    # Weak duality tested on the stored primal. The maximum over all
    # directions was checked separately by dense matrix replay in compute.
    weighted = 0.
    cost = sum(r*b for r, b in zip(p["rho"], loads))
    for u, s, d, n, t in zip(p["per_user"], p["signal"], p["denominator"], offset, p["t"]):
        _need(d >= n and s > 0., "interference sign")
        _same(u, s/d)
        weighted += t*s/n
        cost += t*(d-n)/n
    _gap(min(p["per_user"]), p["upper"], p["gap"])
    _need(cost > 0. and weighted <= p["upper"]*cost + 1e-8*max(1., weighted),
          "price inequality")
    _need(_number(p["dense_error"]) and 0 <= p["dense_error"] < _AUDIT, "dense replay")
    _int(p["steps"], 0, 120)
    _int(p["lp"], 0, 20)
    _int(p["status"], -1)
    _need(p["certified"] is (-1e-9 <= p["gap"] <= _PRICE), "price stop")
    if "correction" in p:
        c = p["correction"]
        _keys(c, "initial_value initial_upper initial_gap rounds lp_status")
        _int(c["rounds"], 1, 32)
        _int(c["lp_status"], -1)
        _need(_number(c["initial_value"]) and c["initial_value"] > 0., "correction value")
        _gap(c["initial_value"], c["initial_upper"], c["initial_gap"])
        _need(not (-1e-9 <= c["initial_gap"] <= _PRICE)
              and p["gap"] <= c["initial_gap"]
              and min(p["per_user"]) >= c["initial_value"]-1e-9*max(1., c["initial_value"]),
              "price correction")
    else:
        _need(p["certified"], "missing correction trace")


def _trials(d, own, starts):
    _int(d["winner"], 0, starts-1)
    trials = d["trials"]
    _need(type(trials) is list and len(trials) == starts, "AP-AO attempts")
    for i, r in enumerate(trials):
        _keys(r, "seed value ok steps calls residual failed outer relative max_power_gap "
              "end_gap end_angle_grad converged")
        _int(r["seed"], i, i)
        _int(r["outer"], 2, 100)
        _int(r["failed"], 0, 6*r["outer"])
        _int(r["steps"], 0, 3000*6*r["outer"])
        _int(r["calls"])
        _vec([r["relative"], r["residual"], r["end_angle_grad"], r["max_power_gap"]], 4)
        _need(_number(r["value"]) and r["value"] > 0. and _number(r["end_gap"])
              and r["max_power_gap"] >= r["end_gap"], "trial endpoint")
        _need((r["failed"] == 0) == (r["residual"] <= 1e-6), "phase subproblem stop")
        _need(r["converged"] is (r["relative"] < 1e-5)
              and (r["converged"] or r["outer"] == 100), "outer stop")
        ok = (r["failed"] == 0 and r["converged"] and r["max_power_gap"] <= _PRICE
              and -1e-9 <= r["end_gap"] <= _PRICE)
        _need(r["ok"] is ok, "start classification")
    top = max(trials, key=lambda r: (r["ok"], r["value"]))
    _need(top["seed"] == d["winner"], "fresh winner")
    initial = own.get("correction", {})
    _same(top["value"], initial.get("initial_value", min(own["per_user"])))
    _same(top["end_gap"], initial.get("initial_gap", own["gap"]))


def _held(p, cap, src, offset):
    _keys(p, "source kind per_user power gt factor")
    _point(p, cap, src["source"], "held")
    k = p["factor"]
    _need(_number(k) and 0. < k <= 1., "power scale")
    _same(k, _factor(cap, src["gt"], src["power"]))
    _same(p["gt"], k*src["gt"])
    for w, old in zip(p["power"], src["power"]):
        _same(w, k*old)
    for ratio, s, d, n in zip(p["per_user"], src["signal"], src["denominator"], offset):
        _same(ratio, k*s/(n + k*(d-n)))


def validate(values, payload):
    """Check arithmetic, all origin/target pairs, stop flags and the whole-vector selection."""
    try:
        _validate(values, payload)
    except (KeyError, TypeError, ArithmeticError, IndexError) as exc:
        raise ValueError("malformed AP-AO evidence") from exc


def _validate(values, payload):
    _inputs(values)
    _keys(payload, "rows evidence")
    e = payload["evidence"]
    _keys(e, "figure profile fixed starts noise_W failed_retunings")
    _int(e["failed_retunings"], 0, len(values)*(len(values)-1))
    _need(e["figure"] == 4 and e["profile"] == "sphere" and e["fixed"] == _FIXED
          and e["fixed"]["signed"] is True and type(e["starts"]) is int and e["starts"] in (3, 9)
          and e["noise_W"] == 1.380649e-23 * 235.3 * 100e6, "reference settings")
    rows = payload["rows"]
    _need(type(rows) is list and len(rows) == len(values), "one AP-AO row per cap")
    by_cap = {}
    for row in rows:
        _keys(row, "x method direct best origins details")
        x = row["x"]
        _need(_number(x) and x in values and x not in by_cap and row["method"] == METHODS[0],
              "row identity")
        d = row["details"]
        _keys(d, "per_user phase_rad offset winner trials no_ris no_ris_offset choices "
              "selected best_per_user margin_over_fresh_upper")
        _need(type(d["phase_rad"]) is list and len(d["phase_rad"]) == 6, "six RIS panels")
        for angles in d["phase_rad"]:
            _vec(angles, 25, -math.pi)
            _need(max(angles) <= math.pi, "principal phase")
        _need(type(d["choices"]) is list and len(d["choices"]) == 2*len(values)-1,
              "one fresh and two candidates per other source")
        own = d["choices"][0]
        _ap(d["no_ris"], x, x, "no_ris", d["no_ris_offset"])
        _ap(own, x, x, "fresh", d["offset"])
        _trials(d, own, e["starts"])
        _vec(d["per_user"], 6)
        _need(d["per_user"] == own["per_user"] and _number(row["direct"])
              and row["direct"] == min(own["per_user"]), "direct must be self-trained")
        by_cap[x] = d

    errors = 0
    for row in rows:
        x, d = row["x"], row["details"]
        _need(d["no_ris_offset"] == by_cap[values[0]]["no_ris_offset"],
              "AP-NoRIS noise and GEO interference changed")
        choices = d["choices"]
        for i, y in enumerate(v for v in values if v != x):
            held, retuned = choices[2*i+1:2*i+3]
            source = by_cap[y]
            _held(held, x, source["choices"][0], source["offset"])
            if "error" in retuned:
                _keys(retuned, "source kind error")
                _need(retuned["kind"] == "retuned" and retuned["source"] == y
                      and retuned["error"] in ("FloatingPointError", "ZeroDivisionError",
                                               "LinAlgError", "ValueError"), "failure record")
                errors += 1
                continue
            _ap(retuned, x, y, "retuned", source["offset"])
            _need(min(held["per_user"]) <= retuned["upper"]+1e-8, "same-phase price bound")
        valid = [p for p in choices if "error" not in p]
        idx = max(range(len(valid)), key=lambda i: min(valid[i]["per_user"]))
        best = valid[idx]
        _vec(row["origins"], 1)
        _vec(d["best_per_user"], 6)
        _need(_number(row["best"]) and row["best"] == min(best["per_user"])
              and d["best_per_user"] == best["per_user"] and d["selected"] == best["kind"]
              and row["origins"] == [best["source"]], "single measured winner")
        _same(d["margin_over_fresh_upper"], row["best"]-choices[0]["upper"])
    _need(errors == e["failed_retunings"], "retuning failure count")
