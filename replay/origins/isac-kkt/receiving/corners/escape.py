"""Local angular restarts across neighboring visibility regions.

Keep the receiving problem, target grid and weights unchanged. Only the
63 predefined local misses are eligible. There are no further transfers.
"""
from inspect_angles import (BASE, states, TOL, CHANGE, FLOOR, np, math, need,
                            stable, mask, diagnostics, near, coordinates, load,
                            pivots, normal, read, write, Counter, argparse, Path)
from retune import search, CAP, choose, TIE

WIDTH = np.pi/180.
RINGS = (2.e-7, WIDTH/100., WIDTH/10., WIDTH)
PASSES = 4


def roots(U,r,i):
    """Roots of u.n = A cos(angle) + B sin(angle) + C on the current line."""
    sx,cx = math.sin(r[0]),math.cos(r[0])
    sy,cy = math.sin(r[1]),math.cos(r[1])
    X,Y,Z = U.T
    if i == 0:
        A,B,C = Z*cy,-Y*cy,X*sy
    else:
        A,B,C = Z*cx-Y*sx,X,np.zeros_like(X)
    need(np.max(abs(A*math.cos(r[i])+B*math.sin(r[i])+C-U@normal(r)[0]))<3.e-14,
         'axis coefficients')
    scale = np.hypot(A,B)
    use = (scale>=1.e-14)&(np.abs(C)<=scale*(1.+5.e-14))
    theta = np.arctan2(B[use],A[use])
    delta = np.arccos(np.clip(-C[use]/scale[use],-1.,1.))
    for surface in (theta+delta,theta-delta):
        distance = (surface-r[i]+np.pi)%(2.*np.pi)-np.pi
        for t in distance[np.abs(distance)<=WIDTH+1.e-13]:
            yield float(r[i]+t)


def probes(x,r):
    """Keep fixed steps and test both sides of each nearby root."""
    seen={tuple(r)}
    for i in np.flatnonzero(x.limits):
        reference = 3*(i//3)
        k = i-reference
        offset = [r[i]+s*d for d in RINGS for s in (1,-1)]
        if k != 2:
            u = x.bs.u[0] if reference==0 else x.ris.u[0]
            angles = r[reference:reference+3]
            for point in roots(u,angles,k):
                for d in (2.e-9,2.e-7,WIDTH/100.):
                    offset.extend((point-d,point+d))
        low,high = max(-x.limits[i],r[i]-WIDTH),min(x.limits[i],r[i]+WIDTH)
        for target in offset:
            v = r.copy()
            v[i] = max(low,min(target,high))
            if tuple(v) not in seen:
                seen.add(tuple(v))
                yield v


def candidates(x,state,work):
    """Return the best admissible neighbor in each class before refining."""
    w,p,r = state
    original = mask(x.channels(r[None]))[0]>0.
    points = list(probes(x,r))
    need(points,'free angles')
    best = {}
    for i in range(0,len(points),36):
        angles = np.stack(points[i:i+36])
        repeats = np.zeros(len(angles),dtype=int)
        y = x.subset(repeats)
        cache = y.channels(angles)
        d = y.metrics(w[None][repeats],y.field(cache,p[None][repeats]))
        other = ((mask(cache)>0.)!=original).any(axis=1)
        ok = stable(y,cache)&(d['overlap']>FLOOR)&(d['inv']>0.)
        need(np.isfinite(d['utility']).all(),'finite trial')
        work['tested'] += len(ok)
        work['blocked'] += int((~ok).sum())
        work['changed_region'] += int((other&ok).sum())
        for j in np.flatnonzero(ok):
            key = 'other' if other[j] else 'same'
            score = float(d['utility'][j])
            if key not in best or score>best[key][0]:
                best[key] = (score,(w,p,angles[j].copy()))
    return best


def assess(x,options,work):
    """Retain an incumbent on a tie unless higher precision supports a change."""
    base = options[0][2]
    peak = max(t[2]['utility'] for t in options)
    # Use the tie check for a near-duplicate of the incumbent. For material
    # gains choose the highest utility, with stop diagnostics as a tie break.
    if peak>base['utility']+TIE:
        shortlist = [t for t in options if peak-t[2]['utility']<1.e-12]
        top = min(shortlist,key=lambda o:(o[2]['side'],-o[2]['utility']))
        check = None
    else:
        top, comparisons = choose(x,options,base)
        work['higher_precision'] += len(comparisons)
        check = dict(comparisons).get(top[0])
        if top[0]!='incoming':
            need(check is not None and check>0.,'positive high-precision difference')
    return top,check


def solve(a,x,state,d,extra):
    work = Counter(tested=0,blocked=0,changed_region=0,starts=0,steps=0,
                   trials=0,capped=0,higher_precision=0)
    path = []
    for j in range(PASSES):
        opts = [('incoming',state,d)]
        if extra is not None and j==0:
            _,suggested = load(extra)
            opts.append(('unselected',suggested,diagnostics(x,suggested)))
        for name,(score,z) in candidates(x,state,work).items():
            rec = diagnostics(x,z)
            near(score,rec['utility'])
            opts.append((name,z,rec))
            # Retain a visibility change even when its immediate gain is
            # negative. A joint solve can recover rate on the new side.
            final,history = search(x,z,cap=CAP)
            work['starts'] += 1
            work['steps'] += history['steps']
            work['trials'] += history['trials']
            work['capped'] += int(history['reason']=='budget')
            best = diagnostics(x,final)
            near(best['utility'],history['after'])
            opts.append((name+'-optimized',final,best))
        prior = d['utility']
        (which,state,d),hp = assess(x,opts,work)
        need(d['utility']>=prior-TIE,'no material loss')
        gain = max(pivots(x,state,d)[1].values())
        path.append(dict(chosen=which,gain=d['utility']-prior,precise_gain=hp,
                         side=d['side'],probe=gain))
        if which=='incoming' or (gain<=CHANGE and d['side']<=TOL):
            break
    return dict(id=a['id'],seed=a['seed'],source=a['source'],why=a['why'],
                path=path,work=dict(work),state=coordinates(state))


def run():
    return [solve(*entry) for entry in states()]


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination',type=Path)
    args = parser.parse_args()
    records = run()
    write(args.destination,records)
    print('Recomputed',len(records),'local angular searches.')

