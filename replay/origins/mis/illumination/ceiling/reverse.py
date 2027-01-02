"""Compare fixed MIS commands to all one-bit words and the two-target two-bit case."""
import argparse
import csv
import io
import json
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
from echo_cells import HOME, MASK, AXES, WINDOW, need, RUNS, np
from exact_geometry import (ONE, ZERO, PI, S, D, Box, inner, total, mag2, rays, aperture,
                            phasor, rat, scene, decimal_gain)
from sphere_transfer import paths

ORDER = 256


def physical(angles, mode):
    if mode == "planar":
        return aperture(angles,-1)
    return paths(angles,mode)[0]


def cube(a):
    def down(n):
        t = n*S*S
        lo, hi = 0, 1 << ((t.bit_length()+2)//3)
        while hi-lo > 1:
            m = (hi+lo)//2
            if m**3 <= t:
                lo = m
            else:
                hi = m
        need(lo**3 <= t < hi**3, "cube root")
        return lo
    need(a.lo >= 0, "nonnegative root")
    return Box(down(a.lo), down(a.hi)+1)


def controls(f, j, run):
    """Read decimal radians alone from one public continuous design."""
    group = 0 if f==15 else j+1
    path = HOME.parent/"polish"/f"group-{group}.json"
    z = json.loads(path.read_bytes(),parse_float=Fraction)
    a, = [v["chosen"]["x"] for v in z["results"] if (v["point"],v["name"]) == (j,run)]
    need(len(a)==164 and max(abs(x) for x in a)<1000, "164 finite angles")
    # Store the conjugate of the physical plate. Expanding the incident
    # path sign -1 requires adding +row/3 turns to the first-layer command.
    first = [phasor(-rat(v)/(PI*2)-ONE*(r//10)/3) for r,v in enumerate(a[:100])]
    last = [phasor(rat(v)/(PI*2)) for v in a[100:]]
    result=[]
    for s in range(9):
        v = list(first)
        for r, y in zip(WINDOW[s],last):
            v[r] = inner(v[r],y)
        result.append(v)
    return result


def recover(rows, commands, eta):
    best = [-1]*len(rows)
    stops = [None]*len(rows)
    for s, v in enumerate(commands):
        power=[]
        for row in rows:
            z = total(inner(a,b) for a,b in zip(row,v,strict=True))
            power.append(eta*mag2(z).square())
        for i,value in enumerate(power):
            ratio = value/(ONE+sum(power[:i]+power[i+1:]))
            if ratio.lo > best[i]:
                best[i], stops[i] = ratio.lo, s
    lo = min(best)
    need(lo>0,"positive feasible floor")
    return Box(lo,lo), "".join(str(i)for i in stops)




@lru_cache(None)
def candidates(bits):
    m = ORDER*(1<<bits)
    z = [phasor(ONE*j/m) for j in range(ORDER)]
    return np.array([[x.center(),y.center()] for x,y in z], np.int64), phasor(ONE/(2*m))[0]


def support(row,bits):
    """Upper envelope over an entire product alphabet via a scalar angle."""
    need(bits in (1,2) and len(row)==100, "aperture")
    uv, keep = candidates(bits)
    need(all(mag2(z).hi <= 16*S for z in row), "coefficient norm at most four")
    a = np.array([[x.center(),y.center()]for x,y in row], np.int64)
    need(np.max(abs(a))<=4*D and np.max(abs(uv))<=D,"dot product range")
    bound = abs(uv@a.T)
    if bits==2:
        bound = np.maximum(bound, abs(uv@(a[:,::-1]*[1,-1]).T))
    # Each complex product has error at most (2*4 + 2*(1+2/D))/D.
    b = int(bound.sum(axis=1).max())+1100*D
    return (b*ONE/(D*D))/keep


def special(rows,eta,mode,angles):
    """One legal price at the third target. The choice only affects tightness."""
    # Approximate one-bit multipliers from the initial physical path search,
    # rounded independently to thousandths. The verifier trusts no saved score.
    weights = [(125,-35),(250,378),(496,0),(-55,-84),(-32,9)]
    w = [(x*ONE/1000,y*ONE/1000) for x,y in weights]
    if mode != "planar":
        # The spherical aperture is centred. Transport each row's arbitrary
        # constant phase before reusing the planar complex prices.
        u = [a+b for a,b in rays(angles)]
        w = [inner(z, phasor((u[2]-v)*3/2)) for z,v in zip(w,u[:2]+u[3:],strict=True)]
    others = rows[:2]+rows[3:]
    price = sum(cube(mag2(z).square()) for z in w)
    residual = []
    for r,(a,b) in enumerate(rows[2]):
        x,y = total(inner(z,(v[r][0],-v[r][1])) for z,v in zip(w,others,strict=True))
        residual.append((a-x,b-y))
    h = support(residual,1)
    high = cube(eta*h.square().square())+price
    return high.square()*high


def alpha(direction,r):
    return (direction[0]*(r//10)+direction[1]*(r%10))/3


def commands(k, stops=None, index=0):
    """Turns on the two physical layers, including the incident-ramp correction."""
    need(k in (1,2), "small setting")
    direction = rays(scene(16,k-1)[0])
    tx = [ONE*(r//10)/3 for r in range(100)]
    x = [tx[r]-alpha(direction[0],r) for r in range(100)]
    y = [ZERO]*64
    if k == 1:
        return [0], x, y
    i,j = stops
    need(0 <= i < 9 and 0 <= j < 9 and i != j, "two distinct positions")
    step = int(np.subtract(AXES[i],AXES[j]) @ [10,1])
    z = [index*ONE/256 + alpha(direction[1], r)-alpha(direction[0],r)
         for r in range(100)]
    occupied = set()
    for first in np.flatnonzero(MASK[i]):
        chain = [int(first)]
        while not MASK[j,chain[-1]]:
            chain.append(chain[-1]+step)
        value = sum(z[r] for r in chain)
        m = (value.lo+value.hi+S)//(2*S)
        delta = (value-m)/len(chain)
        v = ZERO
        for r in chain:
            x[r] -= v + delta/2
            v += delta-z[r]
            if not MASK[j,r]:
                t, = np.flatnonzero(WINDOW[j]==r)
                need(t not in occupied, "unique slide coordinate")
                y[t] = v
                occupied.add(t)
    need(len(occupied)==64,"all moving cells")
    return list(stops), x, y


def deployed(k, stops=None, index=0):
    s,x,y = commands(k,stops,index)
    out=[]
    for p in s:
        w = list(x)
        for r,t in zip(WINDOW[p],y):
            w[r] += t
        out.append([phasor(-c) for c in w])
    return out


def achieved(model, phases, eta):
    ratios = []
    for i,v in enumerate(phases):
        power = []
        for row in model:
            u = total(inner(a,b) for a,b in zip(row,v,strict=True))
            power.append(mag2(u).square()*eta)
        ratios.append(power[i]/(1+sum(power[:i]+power[i+1:])))
    return min(ratios,key=lambda a:a.lo)




def decimal(n):
    q,r = divmod(n,10**9)
    return f"{q}.{r:09d}"


def rows():
    for f in (15,16):
        for j in range(6):
            angles, dbm = scene(f,j)
            k = len(angles)
            closed = deployed(k,(0,8),0) if k<=2 else None
            for run in RUNS:
                eta = decimal_gain(run,dbm)
                fixed = controls(f,j,run)
                for mode in ("planar","phase","spread"):
                    a = physical(angles,mode)
                    low, positions = recover(a,fixed,eta)
                    lower = low.lower(10**9)
                    trial = achieved(a,closed,eta).lower(10**9) if closed else None
                    for bits in ((1,2) if k<=2 else (1,)):
                        b = min((support(r,bits) for r in a),key=lambda x:x.hi)
                        plain = (eta*b.square().square()).upper(10**9)
                        high = plain
                        if k==6 and run=="archived":
                            high = min(high, special(a,eta,mode,angles).upper(10**9))
                        yield dict(figure=f, point=j, targets=k, dBm=dbm,
                                   coefficient=run, mode=mode, bits=bits,
                                   selected_stops="-".join(positions),
                                   mis_lower=decimal(lower), coherent_ris_upper=decimal(plain),
                                   ris_upper=decimal(high), mis_above_all_ris=int(lower>high),
                                   chain_lower=decimal(trial) if trial is not None else "")


def run(path=None):
    data = list(rows())
    need(len(data)==84,"complete comparison")
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(data)
    content = stream.getvalue().encode()
    if path is not None:
        with path.open("xb") as h:
            h.write(content)
    else:
        need(content==(HOME/"opposite.csv").read_bytes().replace(b"\r\n",b"\n"),"opposite")
    return data


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", type=Path, help="new CSV path")
    args = cli.parse_args()
    records = run(args.write)
    print(sum(r["mis_above_all_ris"] for r in records),"of",len(records),
          "MIS lower bounds strictly above the whole indicated alphabet")
