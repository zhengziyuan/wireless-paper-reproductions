"""Power-dependent placement, with one independent choice per user layout."""
from __future__ import annotations

from cmath import exp
from itertools import combinations
from math import dist, fsum, isfinite, log2, sqrt, tau

PARAMETER = "Total transmit power"
UNIT = "dBm"
DEFAULTS = (9., 22., 30.)
BOUNDS = (9., 33.)
METRIC = "Mean slow objective"
SCORE_UNIT = "bit/s/Hz"
METHODS = ("MRT", "ZF")

N, M, K = 6, 5, 100
LAYOUTS, SLOTS = 2, 10
BOX = (3., 2.)
STARTS = ("warm", "spread", "compact")
PRIMAL, ACTIVE, DUAL = 2e-9, 1e-7, 1e-4


def _check(ok, label):
    if not ok:
        raise ValueError("MA: " + label)


def _watts(x):
    return 10.**((x-30.)/10.)


def _runs(notes):
    """Record raw terminations separately from the feasibility/retention flags."""
    result = {}
    for name, raw in notes.items():
        row = {key: float(raw[key]) for key in
               ("initial", "objective", "slack", "gradient", "comp")}
        row.update({key: int(raw[key]) for key in ("steps", "calls", "status")})
        row.update({key: bool(raw[key]) for key in ("used", "stationarity", "limit")})
        result[name] = row
    return result


def compute(values):
    import numpy as np
    from scipy.optimize import nnls
    from solve_one import path_to
    path_to("ma")
    from plan import plan
    from channels import load_bank, population
    from archive import historical, inspect_feasible, region, score
    from improve import tiled
    from accelerate import Criterion, Geometry, optimize

    cfg = plan()["p-100-30"]
    area, pitch = cfg["aperture"], cfg["pitch"]
    _check((cfg["n"], cfg["m"], cfg["kappa"], cfg["power"], area, pitch, cfg["trace"])
           == (N, M, K, 1., 2., 2., 600), "original 30 dBm setup")
    u, b, z = population(load_bank(), N, M, range(LAYOUTS))
    geom = Geometry(N, region(N, area))
    eye = np.eye(2*N)
    xs = tuple(map(float, values))

    def faces(t, grad):
        # Expose the active normals and dual witness for the *receiving* problem.
        closest, wall = inspect_feasible(t[None], geom.box, eps=4e-9)
        flat = t.ravel()
        slack = np.r_[geom.slack(flat), geom.b-flat, geom.b+flat]
        idx = np.flatnonzero(slack <= ACTIVE)
        normals = np.vstack((geom.jac(flat), -eye, eye))[idx]
        mu = nnls(normals.T, -grad, maxiter=500)[0] if len(idx) else np.empty(0)
        error = float(np.max(np.abs(grad + normals.T @ mu)))
        comp = float(np.max(np.abs(mu * slack[idx]))) if len(idx) else 0.
        return dict(distance=closest, wall=wall, faces=idx.tolist(),
                    prices=mu.tolist(), residual=max(error, comp))

    def train(mode, x):
        p = _watts(x)
        # Match solve_one.position's first accepted stop, not sweep number 600.
        first = historical(mode, N, u, b, K, p, area, pitch, record=cfg["trace"])
        seeds = dict(warm=first["t"], spread=tiled(N, pitch, LAYOUTS),
                     compact=tiled(N, .5, LAYOUTS))
        fit = optimize(mode, N, u, b, K, p, area, seeds)
        cases = []
        for g, audit in enumerate(fit["audit"]):
            coord = dict(t=first["t"][g].tolist(), slow=float(first["value"][g]),
                         sweep=int(first["s"][g]), relative=float(first["relative"][g]),
                         bound=float(first["bound"][g]), monitor=first["diagnostics"][g].tolist())
            cases.append(dict(coordinate=coord, t=fit["t"][g].tolist(),
                              runs=_runs(audit["runs"]), start=audit["selected"],
                              stopped=bool(audit["stationarity"])))
        return first["t"], fit["t"], cases

    # No diffuse draws or sample rates enter training, screening or tie breaking.
    bank = {(mode, x): train(mode, x) for mode in METHODS for x in xs}
    frozen = []
    for mode in METHODS:
        for i, x in enumerate(xs):
            first, direct, cases = bank[mode, x]
            chosen, origins, own, kept = [], [], [], []
            for g, q in enumerate(cases):
                objective = Criterion(mode, N, u[g], b[g], K, _watts(x))
                candidates = [bank[mode, y][1][g] for y in xs]
                results = [objective(t.ravel()) for t in candidates]
                scores = [float(item[0]) for item in results]
                _check(all(map(isfinite, scores)), "nonfinite candidate")
                # On exact ties keep the diagonal, then prefer the first source.
                j = max(range(len(xs)), key=lambda h: (scores[h], h == i))
                q.update(slow_by_origin=scores,
                         direct_test=faces(direct[g], results[i][1]),
                         best_test=faces(candidates[j], results[j][1]))
                origins.append(xs[j])
                chosen.append(candidates[j])
                own.append(scores[i])
                kept.append(scores[j])
            d = dict(watts=_watts(x), cases=cases, stopped=sum(q["stopped"] for q in cases),
                     mean_slow_gain=sum(v-q["coordinate"]["slow"] for v, q in zip(own, cases))/LAYOUTS)
            row = dict(x=x, method=mode, direct=sum(own)/LAYOUTS, best=sum(kept)/LAYOUTS,
                       origins=origins, details=d)
            frozen.append((row, first, direct, np.stack(chosen)))

    # Only now construct instantaneous channels and beams at the receiving power.
    rows = []
    for row, first, direct, kept in frozen:
        d = row["details"]
        for tag, t in (("initial", first), ("direct", direct), ("best", kept)):
            rates, norm, leak = score(t, u, b, z, K, d["watts"], row["method"])
            d[tag+"_draws"] = rates.tolist()
            d[tag+"_fast"] = float(rates.mean(axis=1).mean() if tag == "initial" else rates.mean())
            prefix = "" if tag == "direct" else tag+"_"
            d[prefix+"power_error"] = float(norm)
            d[prefix+"leakage"] = float(leak)
        rows.append(row)

    # Whitened diffuse amplitudes are shared once, in layout/slot/antenna/user order.
    witness = dict(layouts=list(range(LAYOUTS)), kappa=K, n=N, m=M, slots=SLOTS,
                   folded=u.tolist(), gain=b.tolist(),
                   real=z.real.ravel().tolist(), imag=z.imag.ravel().tolist())
    return dict(rows=rows, evidence=witness)


def _number(x):
    return type(x) in (float, int) and isfinite(x)


def _close(x, y, label, tolerance=2e-8):
    _check(_number(x) and _number(y) and abs(x-y) <= tolerance, label)


def _inner(a, b):
    return sum(x.conjugate()*y for x, y in zip(a, b, strict=True))


def _norm2(a):
    return fsum(abs(t)**2 for t in a)


def _null_energy(columns, i):
    """Energy remaining after projection off every other column.

    Modified Gram-Schmidt with reorthogonalization. No inverse Gram matrix
    and no sample precoder from the optimization implementation are used.
    """
    basis = []
    for index in [j for j in range(M) if j != i] + [i]:
        v = columns[index]
        for _ in range(2):
            for q in basis:
                dot = _inner(q, v)
                v = [a-dot*b for a, b in zip(v, q, strict=True)]
        norm = sqrt(_norm2(v))
        _check(norm > 0, "rank-deficient projection")
        if index == i:
            return norm*norm
        basis.append([a/norm for a in v])


def _directions(t, u):
    return [[exp(1j*tau*(x*v+y*w)) for x, y in t] for v, w in u]


def _slow(mode, t, u, b, p):
    h = _directions(t, u)
    g = [p*value for value in b]
    q = K/(1+K)
    if mode == "ZF":
        # The inverse diagonal reciprocal is an augmented-column residual.
        aug = [[sqrt(q/N)*a for a in col] +
               [float(i == j)/sqrt(1+K) for j in range(M)] for i, col in enumerate(h)]
        return fsum(log2(1+g[i]*(N-M)/M*_null_energy(aug, i)) for i in range(M))
    c = N*(2*K+1)/(1+K)**2
    result = 0.
    for i in range(M):
        interference = fsum(g[i]*g[j]*(c+q*q*abs(_inner(h[i], h[j]))**2)
                            for j in range(M) if i != j)
        result += log2(1 + g[i]**2*(N*N+c)/(N*fsum(g)+interference))
    return result


def _fast(mode, h0, diffuse, p):
    h = [[(a+z)/sqrt(1+K) for a, z in zip(line, noise, strict=True)]
         for line, noise in zip(h0, diffuse, strict=True)]
    if mode == "ZF":
        return fsum(log2(1+p/M*_null_energy(h, i)) for i in range(M))
    noise = fsum(map(_norm2, h))/p
    return fsum(log2(1+_norm2(col)**2 /
                      (noise+fsum(abs(_inner(col, other))**2
                                  for j, other in enumerate(h) if j != i)))
                for i, col in enumerate(h))


def _geometry(t):
    _check(len(t) == N and all(len(pt) == 2 and all(map(_number, pt)) for pt in t), "array")
    pairs = list(combinations(range(N), 2))
    spacing = [dist(t[i], t[j]) for i, j in pairs]
    z = [v for pt in t for v in pt]
    walls = [BOX[k % 2]-sign*v for sign in (1, -1) for k, v in enumerate(z)]
    slacks = [r*r-.25 for r in spacing] + walls
    _check(min(slacks) >= -PRIMAL-1e-12, "minimum spacing or wall")
    return min(spacing), min(walls), slacks, pairs


def _face_check(info, t, slow):
    distance, wall, slack, pairs = _geometry(t)
    _close(info["distance"], distance, "spacing witness", 1e-12)
    _close(info["wall"], wall, "wall witness", 1e-12)
    ids, prices = info["faces"], info["prices"]
    _check(ids == sorted(set(ids)) and len(ids) == len(prices)
           and all(type(i) is int and 0 <= i < len(slack) for i in ids), "active set")
    _check(all((s <= ACTIVE+1e-12 if i in ids else s >= ACTIVE-1e-12)
               for i, s in enumerate(slack)), "active threshold")
    # Independently reconstruct grad J + sum_i mu_i grad slack_i.
    # Central differences use the smooth objective extended beyond the box.
    step = 1.e-6
    residual = []
    for k in range(2*N):
        a = [pt[:] for pt in t]
        b = [pt[:] for pt in t]
        a[k//2][k%2] += step
        b[k//2][k%2] -= step
        residual.append((slow(a)-slow(b))/(2*step))
    comp = 0.
    for index, price in zip(ids, prices):
        _check(_number(price) and price >= 0, "negative price")
        comp = max(comp, abs(price*slack[index]))
        if index < len(pairs):
            i, j = pairs[index]
            for axis in range(2):
                amount = 2*price*(t[i][axis]-t[j][axis])
                residual[2*i+axis] += amount
                residual[2*j+axis] -= amount
        else:
            k = index-len(pairs)
            residual[k % (2*N)] += -price if k < 2*N else price
    test = info["residual"]
    _check(_number(test) and test >= 0, "residual sign")
    _close(test, max(comp, max(map(abs, residual))), "finite-difference residual", 2e-5)


def _case_check(case, slow):
    coord = case["coordinate"]
    _geometry(coord["t"])
    _close(coord["slow"], slow(coord["t"]), "first criterion")
    _check(0 < coord["bound"] <= coord["slow"]+1e-8 and
           -1e-8 <= coord["relative"] < 5e-5 and
           type(coord["sweep"]) is int and 1 <= coord["sweep"] <= 10000, "coordinate stop")
    support, primal, lower, fallback, moves, change = coord["monitor"]
    _check(0 <= support <= 1 and 0 <= primal <= 1 and -1e-8 <= lower <= 0
           and -1e-8 <= change <= 0 and 0 <= fallback <= moves
           and moves == N*max(600, coord["sweep"]), "coordinate certificate")
    runs = case["runs"]
    _check(set(runs) == set(STARTS), "seed labels")
    accepted = {}
    for name in STARTS:
        trial = runs[name]
        pitch = .5 if name == "compact" else 2.
        start = coord["t"] if name == "warm" else [
            [x*pitch, y*pitch] for y in (-.5, .5) for x in (-1., 0., 1.)]
        _close(trial["initial"], slow(start), "joint starting value")
        _check(all(_number(trial[k]) for k in
                   ("objective", "slack", "gradient", "comp")) and
               min(trial["gradient"], trial["comp"]) >= 0 and
               all(type(trial[k]) is int for k in ("steps", "calls", "status"))
               and trial["steps"] >= 0 and trial["calls"] >= 1, "joint diagnostics")
        ok = (trial["slack"] >= -PRIMAL and trial["objective"] >= trial["initial"]-1e-9)
        use = ok and trial["objective"] >= trial["initial"]
        hit = trial["steps"] >= 320
        passes = ok and max(trial["gradient"], trial["comp"]) <= DUAL and not hit
        _check(trial["used"] is use and trial["limit"] is hit
               and trial["stationarity"] is passes, "joint stopping flags")
        accepted[name] = trial["objective"] if use else trial["initial"]
    winner = max(STARTS, key=accepted.get)
    _check(case["start"] == winner, "joint seed choice")
    _close(accepted[winner], slow(case["t"]), "direct position from selected seed")
    _check(accepted[winner] >= coord["slow"]-1e-8, "first design retention")
    stopped = case["direct_test"]["residual"] <= DUAL and not runs[winner]["limit"]
    _check(case["stopped"] is stopped, "selected stopping flag")


def _input_check(record):
    _check((record["layouts"], record["slots"], record["kappa"], record["n"], record["m"])
           == (list(range(LAYOUTS)), SLOTS, K, N, M), "input dimensions")
    u, b = record["folded"], record["gain"]
    _check(len(u) == len(b) == LAYOUTS, "population")
    for directions, gains in zip(u, b):
        _check(len(directions) == len(gains) == M and
               all(len(v) == 2 and v[1] >= 0 and _norm2(v) <= 1+1e-12 for v in directions)
               and all(1e7*70**-2.8 <= value <= 1e7*50**-2.8 for value in gains),
               "folded geometry and gain")
    real, imag = record["real"], record["imag"]
    _check(len(real) == len(imag) == LAYOUTS*SLOTS*N*M, "shared diffuse samples")
    z = [complex(a, b) for a, b in zip(real, imag)]
    # Transpose each slot into M column vectors of length N.
    return [[[[z[((g*SLOTS+s)*N+antenna)*M+user] for antenna in range(N)]
              for user in range(M)] for s in range(SLOTS)] for g in range(LAYOUTS)]


def _slot_check(d, tag, mode, samples, p, h0, g):
    saved = d[tag+"_draws"]
    _check(len(saved) == LAYOUTS and len(saved[g]) == SLOTS, "sample count")
    for line, sample in zip(saved[g], samples[g]):
        _close(line, _fast(mode, h0, sample, p), "instantaneous rate")
    prefix = "" if tag == "direct" else tag+"_"
    _check(0 <= d[prefix+"power_error"] <= 1e-9, "power budget")
    leak = d[prefix+"leakage"]
    _check(0 <= leak < 1e-12 if mode == "ZF" else leak == 0, "ZF leakage")


def _validate(xs, payload):
    rows, inputs = payload["rows"], payload["evidence"]
    samples = _input_check(inputs)
    bank = {(row["method"], row["x"]): row for row in rows}
    _check(len(rows) == len(bank) and set(bank) == {(mode, x) for mode in METHODS for x in xs},
           "power/method combinations")
    for (mode, x), row in bank.items():
        d = row["details"]
        p = _watts(x)
        _close(d["watts"], p, "dBm conversion", 1e-14)
        _check(len(d["cases"]) == len(row["origins"]) == LAYOUTS, "layout count")
        own, kept, initial = [], [], []
        diagonal = xs.index(x)
        for g, case in enumerate(d["cases"]):
            u, b = inputs["folded"][g], inputs["gain"][g]

            def slow(t):
                return _slow(mode, t, u, b, p)

            _case_check(case, slow)
            scores = case["slow_by_origin"]
            _check(len(scores) == len(xs), "missing power candidate")
            places = [bank[mode, y]["details"]["cases"][g]["t"] for y in xs]
            for candidate, offered in zip(places, scores):
                _close(offered, slow(candidate), "receiving score")
            j = max(range(len(xs)), key=lambda k: (scores[k], k == diagonal))
            _check(row["origins"][g] == xs[j], "origin or tie order")
            own.append(scores[diagonal])
            kept.append(scores[j])
            initial.append(case["coordinate"]["slow"])
            _check(kept[-1] >= own[-1] >= initial[-1]-1e-8, "slow retention")
            _face_check(case["direct_test"], case["t"], slow)
            _face_check(case["best_test"], places[j], slow)
            for tag, t in (("initial", case["coordinate"]["t"]),
                           ("direct", case["t"]), ("best", places[j])):
                spec = _directions(t, u)
                h0 = [[a*sqrt(K*gain) for a in vector] for vector, gain in zip(spec, b)]
                _slot_check(d, tag, mode, samples, p, h0, g)

        _check(row["direct"] == sum(own)/LAYOUTS and row["best"] == sum(kept)/LAYOUTS,
               "reported slow means")
        _close(d["mean_slow_gain"], row["direct"]-sum(initial)/LAYOUTS, "joint gain")
        _check(d["stopped"] == sum(q["stopped"] for q in d["cases"]), "stopping count")
        for tag in ("initial", "direct", "best"):
            samples_used = d[tag+"_draws"]
            _close(d[tag+"_fast"], fsum(map(fsum, samples_used))/(LAYOUTS*SLOTS),
                   "two-level sample mean", 1e-11)


def validate(values, payload):
    """Verify choices, controls, stops and all realized rates without importing solvers."""
    try:
        _validate(tuple(values), payload)
    except (KeyError, TypeError, IndexError, ArithmeticError, AttributeError) as exc:
        raise ValueError("MA: malformed numerical record") from exc
