"""Transfer the planar support to 10 m paths without assuming a spherical symmetry."""
from functools import lru_cache
from exact_geometry import (ONE, ZERO, Box, S, inner, mag2, total, rays, phasor,
                            decimal_gain, scene, same_power)
from echo_cells import controls, need


@lru_cache(None)
def paths(angles, mode):
    need(mode in ("phase", "spread"), "10 m submodel")
    cells = []
    for i in range(10):
        for j in range(10):
            x, y = ONE*(2*i-9)/240, ONE*(2*j-9)/240
            square = x.square()+y.square()
            incident = (100 + 20*x + square).root()
            cells.append((x, y, square, incident))
    rows = []
    paths_by_target = []
    ideal = []
    for a,b in rays(angles):
        path = []
        for x,y,square,incident in cells:
            projection = a*x+b*y
            departure = (100 - 20*projection + square).root()
            weight = ONE if mode == "phase" else ONE*100/(incident*departure)
            full = phasor(-40*(incident+departure-20))
            residual = 40*(departure-10+projection)
            path.append((weight, full, residual))
        rows.append(tuple((weight*z[0],weight*z[1]) for weight,z,_ in path))
        ideal.append(sum(weight for weight,_,_ in path))
        paths_by_target.append(path)

    # Every decomposition of the residual into a row and a column phase
    # is legal. The median sweeps supply convenient dyadic reference angles.
    def median(v):
        z = sorted(v)
        return (z[(len(z)-1)//2]+z[len(z)//2])//2

    angles_int = [[(q.lo+q.hi)//2 for w,z,q in row] for row in paths_by_target]
    shift = [0]*100
    for _ in range(6):
        own = [median(q-r for q,r in zip(row,shift)) for row in angles_int]
        shift = [median(row[j]-u for row,u in zip(angles_int,own)) for j in range(100)]
    # Extending the common first-layer coefficient to the closed unit
    # disk costs nothing in the planar upper bound. Trim the median to 1.
    common = [min(S,median((w.lo+w.hi)//2 for w,z,q in col))
              for col in zip(*paths_by_target)]
    need(min(common)>=0, "disk radius")
    deviation = []
    for path,u in zip(paths_by_target,own):
        cost = ZERO
        for (weight,_,excess),v,gain in zip(path,shift,common):
            ref = Box(u+v,u+v)
            x, y = phasor(ref-excess)
            cost += mag2((x*weight-Box(gain,gain), y*weight)).root()
        deviation.append(cost)
    return rows, deviation, ideal


def evaluate(run, figure, point, mode, planar):
    angles, dbm = scene(figure, point)
    k = len(angles)
    rows, eps, ideal = paths(angles,mode)
    eta = decimal_gain(run,dbm)
    word = controls(run,figure,point)
    lut = ((ONE,ZERO), (ZERO,-ONE), (-ONE,ZERO), (ZERO,ONE))
    scores = []
    for i,v in enumerate(word):
        echoes = []
        for z in rows:
            value = total(inner(a, lut[b]) for a,b in zip(z,v,strict=True))
            echoes.append(eta*mag2(value).square())
        scores.append(echoes[i]/(1+sum(echoes[:i]+echoes[i+1:])))
    feasible = Box(min(g.lo for g in scores), min(g.hi for g in scores))
    avg = sum(eps)/k
    conditional = min(planar+avg, sum(ideal)/k, key=lambda x:x.hi)
    distinct = conditional.square().square()*eta
    if k == 1:
        repeat = ZERO
    else:
        # same_power encloses H_ij^2, with H_ij the squared field cap.
        cap = same_power(angles).root().root() + max(eps,key=lambda x:x.hi)
        echo = cap.square().square()*eta
        repeat = echo/(1+echo)
    return avg, conditional, repeat, distinct, feasible
