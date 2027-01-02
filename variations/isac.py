"""Finite-sample weight sensitivity of a single rotatable-array configuration.

Only compute() imports the model. The reader-side checks use built-in scalar
arithmetic on two path records and the actual selected or rejected controls.
"""
from dataclasses import replace
import cmath
import math

PARAMETER = "Sensing weight rho"
UNIT = "per unit NMSE"
DEFAULTS = (1.0, 10.0, 37.5)
BOUNDS = (0.1, 100.0)
METRIC = "Mean weighted utility"
SCORE_UNIT = "weighted score"
METHODS = ("Joint Newton",)
_SEEDS = (1, 2)
_METRICS = ("rate", "nmse", "utility")
_GRAD = ("precoder", "phases", "rotation")
_ERRORS = ("power_error", "modulus", "box")
_PRE_GRAD = ("w_residual", "phase_residual", "rotation_residual")
_TOL = 1e-5
_CAP = 140


def _need(ok, message):
    if not ok:
        raise ValueError(message)


def _number(x):
    _need(type(x) in (int, float) and math.isfinite(x), "finite scalar required")
    return x


def _weights(values):
    _need(1 <= len(values) <= 5, "one through five weights")
    w = [float(_number(x)) for x in values]
    _need(BOUNDS[0] <= w[0] and w[-1] <= BOUNDS[1] and
          all(a < b for a, b in zip(w, w[1:])), "increasing weights in bounds")
    return w


def _close(a, b, label, tol=1e-9):
    _need(math.isclose(_number(a), _number(b), rel_tol=tol, abs_tol=tol), label)


def _pairs(v):
    return [[float(a.real), float(a.imag)] for a in v.flat]


def _links(scene):
    # For each aperture the first four directions are the two user pairs.
    # The last two are the aperture's side of the two shared bridge paths.
    def side(p):
        return dict(directions=p.u[0, [0, 1, 2, 3, -2, -1]].tolist(), gains=_pairs(p.taps))
    return dict(seed=int(scene.seed[0]), bs=side(scene.bs), ris=side(scene.ris),
                bridge=_pairs(scene.cross))


def _reference(samples):
    """Same stage boundaries and fields as the short rotation example."""
    before = [s["pre"] for s in samples]
    def average(name):
        return (before[0][name] + before[1][name]) / 2
    after = []
    for s in samples:
        z = s["newton"]
        item = {name: z[name] for name in (*_METRICS, *_ERRORS, "steps", "reason", "gain")}
        item.update(residual=z["final"], branch_residual=z["horizon"])
        after.append(item)
    return dict(figure=3, id=42, b=2, power_dBm=30, channels=2,
                experiment="independent joint rotation",
                utility=average("utility"), rate=average("rate"), nmse=average("nmse"),
                joint_stop_fraction=average("joint_stop"),
                residuals={k:max(r[k] for r in before) for k in (*_ERRORS, *_PRE_GRAD)},
                second_order=after)


def _select(cells, own):
    # A tie at the numerical maximum keeps the direct solution if possible.
    return max(range(len(cells)), key=lambda i: (cells[i][0], i == own, -i))


def compute(values):
    weights = _weights(values)
    from solve_one import path_to
    path_to("isac")
    from experiments import (solve, layout, optimize, refine, record, BLOCKS, JOINT, KEYS)
    path_to("isac-kkt")
    from newton_phase import search

    base = layout()[0][42]
    _need(base.vector() == [2, 2, 2, 2, 30, 10, 90, 90, 0], "example configuration")
    _need(BLOCKS.outer == 12 and JOINT.steps == 360, "first-stage budgets")
    points = [replace(base, rho=x) for x in weights]
    evidence = dict(setting=42, seeds=list(_SEEDS), weights=weights, paths=[], runs=[],
                    cell_columns=["utility", *_GRAD], reference=None)
    states = []
    for point in points:
        # Preserve the original two-row batch even for an off-grid weight.
        if point.rho == 10.0:
            _, packet = solve(42, list(_SEEDS))
            joint = tuple(packet[name] for name in ("w", "phase", "angle"))
            records = packet["records"]
        else:
            batch = point.active(list(_SEEDS))
            initial, blocks, _ = optimize(batch, BLOCKS)
            joint, stats, _ = refine(batch, initial, JOINT)
            records = record(batch.seed, blocks, stats)
        solved, samples = [], []
        for i, seed in enumerate(_SEEDS):
            scene = point.active([seed])
            if not states:
                evidence["paths"].append(_links(scene))
            else:
                _need(_links(scene) == evidence["paths"][i], "channel changed with weight")
            pre = dict(zip(KEYS, map(float, records[i]), strict=True))
            updated, report = search(scene, tuple(v[i] for v in joint), cap=_CAP)
            obs = scene.diagnostics(*(v[None] for v in updated))
            item = {k:float(v[0]) for k,v in obs.items()}
            item.update({k:float(report[k]) for k in ("initial", "final", "gain", "horizon",
                         "slack", "reaction", "minimum_cosine")})
            item.update({k:int(report[k]) for k in ("steps", "trials", "shrinks", "held",
                         "along", "binding", "cauchy", "mask_changes")})
            item["reason"] = report["reason"]
            w, phi, ang = updated
            samples.append(dict(seed=seed, pre=pre, newton=item, W=_pairs(w),
                                phase=_pairs(phi), angles=ang.tolist()))
            solved.append(updated)
        if point.rho == 10.0:
            evidence["reference"] = _reference(samples)
        evidence["runs"].append(dict(weight=point.rho, samples=samples))
        states.append(solved)

    # The candidate set is now closed. Scores and gradients below are for the
    # receiving weight, even if the candidate was found at another weight.
    rows = []
    for i, point in enumerate(points):
        evaluated, origins, own, kept = [], [], [], []
        for j, seed in enumerate(_SEEDS):
            scene = point.active([seed])
            cells = []
            for h, trained in enumerate(states):
                obs = scene.diagnostics(*(v[None] for v in trained[j]))
                trained_at = evidence["runs"][h]["samples"][j]["newton"]
                for k in ("rate", "nmse", "overlap", "inv", *_ERRORS):
                    _close(float(obs[k][0]), trained_at[k], "fixed control at new weight")
                cells.append([float(obs[k][0]) for k in evidence["cell_columns"]])
            win = _select(cells, i)
            origins.append(weights[win])
            evaluated.append(dict(seed=seed, cells=cells, winner=win,
                                  gain=cells[win][0]-cells[i][0],
                                  receiving_residual=max(cells[win][1:])))
            for h, group in ((i, own), (win, kept)):
                z = evidence["runs"][h]["samples"][j]["newton"]
                group.append((cells[h][0], z["rate"], z["nmse"]))
        direct, dr, de = ((a+b)/2 for a,b in zip(*own, strict=True))
        best, br, be = ((a+b)/2 for a,b in zip(*kept, strict=True))
        rows.append(dict(x=point.rho, method=METHODS[0], direct=direct, best=best,
                         origins=origins, details=dict(direct_rate=dr, direct_nmse=de,
                         best_rate=br, best_nmse=be, samples=evaluated)))
    return dict(rows=rows, evidence=evidence)


def _vector(a, n):
    _need(type(a) is list and len(a) == n, "vector length")
    return [_number(x) for x in a]


def _complex(a, n):
    _need(type(a) is list and len(a) == n, "complex vector length")
    return [complex(*_vector(t, 2)) for t in a]


def _response(u, angles, n, offset, cosines):
    """Scalar check via three inverse rotations of a unit direction."""
    x,y,z = _vector(u, 3)
    _close(x*x+y*y+z*z, 1., "direction", 1e-12)
    a,b,c = angles
    y,z = math.cos(a)*y+math.sin(a)*z, -math.sin(a)*y+math.cos(a)*z
    x,z = math.cos(b)*x-math.sin(b)*z, math.sin(b)*x+math.cos(b)*z
    x,y = math.cos(c)*x+math.sin(c)*y, -math.sin(c)*x+math.cos(c)*y
    cosines.append(abs(z))
    peak = math.sqrt(6)*max(z, 0.)
    shift = (n-1)/2
    return [peak*cmath.exp(2j*math.pi*(offset*u[0]/.1 + ((i-shift)*x+(j-shift)*y)/2))
            for j in range(n) for i in range(n)]


def _columns(paths, angles, n, offset, cosines):
    directions, gains = paths["directions"], _complex(paths["gains"], 4)
    _need(len(directions) == 6, "four user and two bridge rays")
    def steering(u):
        return _response(u, angles, n, offset, cosines)
    a = [steering(u) for u in directions]
    fields = [[gains[t]*v+gains[t+1]*w for v,w in zip(a[t],a[t+1],strict=True)]
              for t in (0,2)]
    for az in range(-180,181,36):
        for el in range(-45,46,18):
            r, s = math.radians(az), math.radians(el)
            fields.append(steering([math.cos(s)*math.cos(r), math.cos(s)*math.sin(r), math.sin(s)]))
    return fields, a[-2:]


def _physical(path, sample):
    """Independently reconstruct all 68 received rows from the retained controls."""
    w = _complex(sample["W"], 24)
    phi = _complex(sample["phase"], 36)
    angles = _vector(sample["angles"], 6)
    z = sample["newton"]
    watts = math.fsum(abs(x)**2 for x in w)
    modulus = max(abs(abs(x)-1) for x in phi)
    box = max(0., max(map(abs, angles))-math.pi/2)
    _close(watts, z["power"], "beam power", 1e-12)
    for reported, measured in zip(_ERRORS, (abs(watts-1), modulus, box), strict=True):
        _close(measured, z[reported], reported, 1e-12)
        _need(measured < 1e-9, "infeasible control")

    cosines = []
    direct, departure = _columns(path["bs"], angles[:3], 2, 0., cosines)
    surface, arrival = _columns(path["ris"], angles[3:], 6, 10., cosines)
    coeff = _complex(path["bridge"], 2)
    _close(min(cosines), z["minimum_cosine"], "visibility margin", 1e-12)
    rate = 0.
    pattern = []
    for k, (h,g) in enumerate(zip(direct, surface, strict=True)):
        # Apply the phase directly to g before forming the two path sums.
        reflected = [coeff[t]*sum(arrival[t][j].conjugate()*phi[j]*g[j] for j in range(36))
                     for t in range(2)]
        f = [h[m]+sum(departure[t][m]*reflected[t] for t in range(2)) for m in range(4)]
        streams = [abs(sum(f[m].conjugate()*w[6*m+j] for m in range(4)))**2 for j in range(6)]
        if k < 2:
            den = .001+math.fsum(s for j,s in enumerate(streams) if j != k)
            rate += math.log2(1+streams[k]/den)
        else:
            pattern.append(math.fsum(streams))
    # Azimuth-major order. The desired grid nodes are (36,27) and (144,9).
    overlap = pattern[6*6+4] + pattern[9*6+3]
    p2 = math.fsum(v*v for v in pattern)
    _need(p2 > 0 and overlap > 0, "vanishing pattern or target")
    error = 1-overlap*overlap/(2*p2)
    _close(rate, z["rate"], "physical sum rate", 2e-8)
    _close(error, z["nmse"], "profiled NMSE", 2e-8)
    _need(math.isclose(overlap, z["overlap"], abs_tol=1e-16, rel_tol=2e-7), "target power")
    _close(overlap/p2, z["inv"], "scale", 2e-7)


def _diagnostic(r, weights, i, j, path):
    _need(r["seed"] == path["seed"] == _SEEDS[j], "draw assignment")
    pre, z = r["pre"], r["newton"]
    _need(pre["seed"] == r["seed"], "initial draw")
    for stage in (pre, z):
        _need(stage["rate"] >= 0 and 0 <= stage["nmse"] <= 1+1e-10, "metric range")
        _close(stage["utility"], stage["rate"]-weights[i]*stage["nmse"], "training utility")
        _need(stage["overlap"] > 1e-14 and stage["inv"] > 0, "finite fitted scale")
        _need(all(0 <= stage[k] < 1e-9 for k in _ERRORS), "power, phase or rotation")
    _close(pre["block_utility"], pre["block_rate"]-weights[i]*pre["block_nmse"], "AO utility")
    _close(pre["block_utility"]-pre["seeded"],
           pre["w_gain"]+pre["phase_gain"]+pre["angle_gain"], "AO block gains", 1e-7)
    _need(all(pre[k] >= 0 and int(pre[k]) == pre[k] for k in
              ("outer", "w_calls", "phase_calls", "angle_calls", "phase_misses", "angle_misses",
               "restarts", "iterations", "calls", "misses", "dropped", "restricted")), "counters")
    _need(pre["initial"] <= pre["seeded"]+1e-8 and pre["seeded"] <= pre["block_utility"]+1e-7
          and pre["block_utility"] <= pre["utility"]+1e-7, "first-stage regression")
    _need(1 <= pre["outer"] <= 12 and pre["block_stop"] in (0,1)
          and (pre["block_stop"] or pre["outer"] == 12), "AO stop")
    _need(1 <= pre["iterations"] <= 360 and pre["joint_stop"] in (0,1), "first-order stop")
    _need(pre["joint_stop"] or pre["iterations"] == 360 or pre["misses"] >= 3,
          "unexplained first-order termination")
    _need(all(pre[k] >= 0 for k in _PRE_GRAD), "negative initial residual")
    _need(all(z[k] >= 0 for k in (*_GRAD, "horizon", "reaction", "slack", "minimum_cosine")),
          "invalid residual or margin")
    _close(z["initial"], max(pre[k] for k in _PRE_GRAD), "initial physical residual", 1e-7)
    _close(z["final"], max(z[k] for k in _GRAD), "final physical residual", 1e-12)
    _close(z["gain"], z["utility"]-pre["utility"], "second-order change", 1e-7)
    _need(z["gain"] >= -1e-10, "second-order regression")
    _need(z["reason"] in ("residual", "no_progress", "roundoff", "budget"), "unknown stop")
    _need((z["reason"] == "residual") == (z["final"] <= _TOL), "residual classification")
    _need(all(type(z[k]) is int and z[k] >= 0 for k in ("steps", "trials", "shrinks", "held",
          "along", "binding", "cauchy", "mask_changes")), "solver counters")
    _need(z["steps"] <= _CAP and z["trials"] >= z["steps"] and
          (z["reason"] != "budget" or z["steps"] == _CAP), "Newton budget")
    _need(z["along"] <= z["steps"] and z["cauchy"] <= z["steps"], "accepted step counters")
    _physical(path, r)


def _compare(row, i, weights, runs):
    _need(set(row) == {"x","method","direct","best","origins","details"}
          and row["method"] == METHODS[0], "method or row fields")
    q = _number(row["x"])
    data = row["details"]
    _need(len(row["origins"]) == len(data["samples"]) == 2, "one choice per draw")
    own, retained = [], []
    for j, result in enumerate(data["samples"]):
        cells = result["cells"]
        _need(result["seed"] == _SEEDS[j] and len(cells) == len(weights), "candidate coverage")
        measures = []
        for h, cell in enumerate(cells):
            score, *residuals = _vector(cell, 4)
            z = runs[h]["samples"][j]["newton"]
            _close(score, z["rate"]-q*z["nmse"], "receiving utility", 1e-11)
            _need(min(residuals) >= 0, "receiving residual")
            if h == i:
                _close(score, z["utility"], "independent score", 1e-12)
                for k, value in zip(_GRAD, residuals, strict=True):
                    _close(value, z[k], "independent residual", 1e-10)
            measures.append((score, z["rate"], z["nmse"]))
        top = max(t[0] for t in measures)
        # Reconstruct the winner without trusting either the label or _select().
        winner = i if measures[i][0] == top else next(h for h,t in enumerate(measures) if t[0] == top)
        _need(type(result["winner"]) is int and result["winner"] == winner
              and _number(row["origins"][j]) == weights[winner], "origin")
        _close(result["gain"], top-measures[i][0], "paired gain", 1e-12)
        _close(result["receiving_residual"], max(cells[winner][1:]), "winner residual", 1e-12)
        own.append(measures[i])
        retained.append(measures[winner])
    for label, pairs in (("direct", own), ("best", retained)):
        u,r,e = ((a+b)/2 for a,b in zip(*pairs, strict=True))
        _close(row[label], u, "mean utility", 1e-12)
        _close(data[label+"_rate"], r, "mean rate", 1e-12)
        _close(data[label+"_nmse"], e, "mean NMSE", 1e-12)
        _close(u, r-q*e, "utility of means")
    _need(row["best"] >= row["direct"], "self candidate lost")
    return retained


def _residual_order(weights, by_x):
    # At each fixed source state the three residuals are scaled distances
    # from affine gradients to fixed convex cones. Check consecutive secants.
    for j in range(len(_SEEDS)):
        c = [by_x[x]["details"]["samples"][j]["cells"] for x in weights]
        for i in range(1, len(weights)-1):
            t = (weights[i]-weights[i-1])/(weights[i+1]-weights[i-1])
            for h in range(len(weights)):
                for k in range(1, 4):
                    a, b, d = (c[idx][h][k] for idx in (i-1, i, i+1))
                    _need(b <= (1-t)*a+t*d+1e-7*(1+max(a,b,d)), "residual convexity")


def _tree(item):
    if type(item) is dict:
        for name, child in item.items():
            _need(type(name) is str, "JSON keys")
            _tree(child)
    elif type(item) is list:
        for child in item:
            _tree(child)
    elif item is not None and type(item) is not str:
        _number(item)


def validate(values, payload):
    """Check training records, both physical channels and all pairwise inequalities."""
    try:
        weights = _weights(values)
        _tree(payload)
        _need(set(payload) == {"rows","evidence"}, "top-level fields")
        proof = payload["evidence"]
        rows = payload["rows"]
        runs = proof["runs"]
        paths = proof["paths"]
        _need(proof["setting"] == 42 and proof["seeds"] == list(_SEEDS) and len(paths) == 2,
              "example scope")
        _need(proof["weights"] == weights and proof["cell_columns"] == ["utility", *_GRAD],
              "candidate matrix order")
        _need(len(rows) == len(weights) == len(runs), "setting count")
        by_x = {_number(row["x"]):row for row in rows}
        _need(sorted(by_x) == weights, "receiving weights")
        for i, run in enumerate(runs):
            _need(run["weight"] == weights[i] and len(run["samples"]) == 2, "independent training")
            for j, sample in enumerate(run["samples"]):
                _diagnostic(sample, weights, i, j, paths[j])
        expected = _reference(runs[weights.index(10.)]["samples"]) if 10. in weights else None
        _need(proof["reference"] == expected, "reference fields")

        result = [_compare(by_x[x], i, weights, runs) for i,x in enumerate(weights)]
        _residual_order(weights, by_x)
        for i, x in enumerate(weights):
            for j in range(i+1, len(weights)):
                y = weights[j]
                for (u,r,e), (v,s,f) in zip(result[i], result[j], strict=True):
                    # No division by the gap between two near-identical weights.
                    tol = 1e-9
                    _need(x*(e-f)-tol <= r-s <= y*(e-f)+tol, "cross-optimality inequalities")
                    _need(e+tol >= f and r+tol >= s and u+tol >= v, "finite-envelope ordering")
                    _need((y-x)*f-tol <= u-v <= (y-x)*e+tol, "supporting slopes")
    except (ArithmeticError, IndexError, KeyError, TypeError) as exc:
        raise ValueError("inconsistent rotation evidence") from exc
