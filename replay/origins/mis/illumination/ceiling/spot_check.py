"""Short, deterministic checks. A full certificate rebuild is a separate mode."""
from echo_cells import (np, scene, vectors, response, WINDOW, MASK, OUTER, AXES, need,
                        RUNS, replay, same_stop)
from exact_geometry import D, S, replay_exact, same_power
from loop_screen import loops
from integer_screen import cycle_cost, exterior, cosine_loss
from star_grid import Star, chains, retention, roots
from disk_step import finish
from spectral_tail import upper
from sphere_transfer import evaluate
from angle_caps import Layer


def chain_solution(stops, a, ratio):
    # Independent constructive check for a fixed output ratio. Every
    # component starts outside the first window and ends outside the second.
    i, j = stops
    step = np.subtract(AXES[i], AXES[j]) @ [10, 1]
    correction = ratio*a[1]/a[0]
    phase = np.zeros(64, complex)
    value = 0.
    for first in np.flatnonzero(MASK[i]):
        cells = [first]
        while not MASK[j, cells[-1]]:
            cells.append(cells[-1]+step)
        alpha = np.angle(np.prod(correction[cells]))/len(cells)
        value += 2*len(cells)*np.cos(alpha/2)
        v = 1.
        for r in cells:
            v *= np.exp(1j*alpha)/correction[r]
            if not MASK[j, r]:
                t, = np.flatnonzero(WINDOW[j] == r)
                phase[t] = v
        need(abs(v-1.) < 2e-11, "anchored path")
    need(np.min(abs(phase)) > 1-2e-11, "all slide phases")
    x = a.copy()
    x[np.arange(2)[:, None], WINDOW[stops]] *= phase
    objective = abs(x[0]+ratio*x[1]).sum()
    need(abs(objective-value) < 1e-9, "chain equalisation")
    return value


def tests():
    tested = 0
    largest = 0.
    for f in (15, 16):
        for j in range(6):
            angles = scene(f, j)[0]
            a = response(vectors(angles))
            for run in RUNS:
                gamma, eta = replay(run, f, j)
                exact_eta, exact_gamma = replay_exact(run, f, j)
                need(abs(eta*S/exact_eta.lo-1) < 1e-12 and
                     abs(gamma*S/exact_gamma.lo-1) < 1e-11, "two-bit feasibility")
                power = same_power(angles) * exact_eta
                need(abs(same_stop(a,eta)-(power/(1+power)).hi/S) < 1e-11,
                     "repeated stop spectrum")
                tested += 1
            if len(a) < 2 or (f == 15 and j > 0):
                continue
            k = len(a)
            b = np.arange(k)[None, :]
            schedule = np.array([0, 2, 3, 4, 5, 8][:k])
            value = cycle_cost(schedule, b, angles)
            thermal = loops(schedule, vectors(angles)[b])[0]
            need(value[0]/D <= thermal+1e-10 and thermal <= value[0]/D + .1, "loop enclosure")
            bound = (exterior(schedule, b, angles)[0]/2-value[0]/k)/D
            star = Star(angles, 8, schedule)
            layer = Layer(schedule, a)
            z = (np.arange(9)[:, None]*np.arange(k)[None, :]) % 8
            phase = np.exp(2j*np.pi*z/8)
            high = star.caps(z)/D-value[0]/(D*k)
            relaxed = layer(phase, thermal/k)
            need(np.min(high-relaxed) >= -1e-9 and np.max(high-relaxed) < .1, "mixed stars")
            largest = max(largest, float(np.max(high-relaxed)))
            need(retention(k,8)/D <= np.sin(np.pi/8)/(k*np.sin(np.pi/(k*8))), "grid factor")
            coeff = roots(angles, 8)
            disk = finish(schedule, coeff, z[:4], 4) / D
            spectral = upper(coeff, schedule, z[:4], 16) / D
            for t in range(5):
                theta = np.exp(1j*(1+t)*np.arange(64)**2 / 43.)
                phi = np.exp(-1j*(2+t)*np.arange(100)**2 / 31.)
                x = a.copy()
                x[np.arange(k)[:, None], WINDOW[schedule]] *= theta
                fwd = x@phi
                ref = a.copy()
                ref[np.arange(k)[:, None], WINDOW[8-schedule]] *= theta[::-1].conj()
                back = ref@phi[::-1].conj()
                need(np.max(abs(abs(fwd)-abs(back))) < 1e-9, "reversed layout")
                need(abs(fwd).sum() <= bound, "support majorant")
                attained = abs(phase@x).sum(axis=1)
                need(np.all(attained <= high+1e-9), "angle envelope")
                need(np.all(attained[:4] <= np.minimum(disk,spectral)+1e-9),
                     "quadratic and spectral support")
            if k == 2:
                for pair in ([0, 1], [0, 8], [2, 7]):
                    p = np.array(pair)
                    cap = chains(angles, p)/D
                    for ratio in [1, 1j, -1, np.exp(-.37j)]:
                        need(chain_solution(p,a,ratio)/2 <= cap+1e-10, "chain majorant")
    ticks = np.arange(0, int(D*np.pi/2), 131, dtype=np.int64)
    need(np.all(cosine_loss(ticks)/D <= 1-np.cos(ticks/D)+1e-12), "cosine sign")
    for j in (0, 2, 5):
        sphere_check(16,j)
    sphere_check(15,5)
    return dict(spherical_controls=16,replays=tested, layouts=6, chain_controls=12, max_star_padding=largest)


def sphere_check(f,j):
    """Direct floating reconstruction with Cartesian paths and exact roots."""
    from echo_cells import controls, ROOTS, level
    from exact_geometry import ONE
    angles, dbm = scene(f,j)
    direction = vectors(angles)
    cells = np.column_stack(((OUTER-4.5)/120.,np.zeros(100)))
    end = 10*np.column_stack((direction,np.cos(np.deg2rad(angles)[:,0])))
    a = np.linalg.norm(cells+[10.,0.,0.],axis=1)
    b = np.linalg.norm(cells[None]-end[:,None],axis=-1)
    phase = np.exp(-80j*np.pi*(a+b-20))
    for mode in ("phase","spread"):
        h = phase if mode=="phase" else phase*100/(a*b)
        for run in RUNS:
            words = ROOTS[controls(run,f,j)]
            power = level(run,dbm)*abs(words@h.T)**4
            ratios = power.diagonal()/(1.+(power*(1-np.eye(len(h)))).sum(axis=1))
            low = evaluate(run,f,j,mode,100*ONE)[4]
            need(abs(ratios.min()*S/low.lo-1.)<1e-9,"Cartesian round-trip")
