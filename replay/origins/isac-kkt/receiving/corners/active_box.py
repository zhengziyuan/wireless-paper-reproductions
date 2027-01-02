"""Separate round for unresolved local designs at nearly active constraints.

Use actual box endpoint values as new feasible starts. Never change the
residual convention. Check the objective on the final, original scale.
"""
from inspect_angles import (BASE,np,local,budget,normal,load,read,write,need,diagnostics,
                            stable,near,pivots,coordinates,Counter,TOL,CHANGE,
                            FLOOR,argparse,Path)
from escape import search,assess,CAP
from horizon import orientation,model
from newton_phase import spectral
from second_order import retract

BOX = 1.e-12
STEPS = 10


def unresolved(folder=BASE):
    for item in read(folder/'states.json'):
        test = item['path'][-1]
        if test['side']>TOL or test['probe']>CHANGE:
            yield item


def feasible(x,state):
    w,t,r = (z[None] for z in state)
    cache = x.channels(r)
    d = x.metrics(w,x.field(cache,t))
    return bool(stable(x,cache)[0] and d['overlap'][0]>FLOOR and d['inv'][0]>0.)


def pinned(x,state):
    """Snap a nearly active coordinate, and try restoring the old contact
    using a different free coordinate. Separation can be extremely small
    when a hemisphere switch and two box walls occur at nearly the same pose.
    """
    w,t,r=state
    active = (x.limits>0.) & (x.limits-abs(r)<=BOX)
    for j in np.flatnonzero(active):
        a = r.copy()
        a[j] = np.copysign(x.limits[j],a[j])
        if a[j]==r[j]:
            continue
        yield 'box', (w,t,a)
        idx = 3*(j//3)
        part = slice(idx,idx+3)
        k = j-idx
        if k==2 or active[idx+1-k]:
            continue
        free = 1-k
        u = x.bs.u[0] if idx==0 else x.ris.u[0]
        v = u@normal(r[part])[0]
        for i in np.flatnonzero(abs(v)<2.e-6):
            for target in (v[i],np.copysign(1.000001e-9 if not x.b else 2.e-15,v[i])):
                b = a.copy()
                for _ in range(3):
                    n,h,_,_ = normal(b[part])
                    grad = u[i]@h[:,free]
                    if abs(grad)<1.e-10:
                        break
                    b[idx+free] -= (u[i]@n-target)/grad
                if np.max(abs(b-r))<1.e-6 and np.all(abs(b)<=x.limits):
                    yield 'contact',(w,t,b)


def close_steps(x,s):
    z = local(x,0,*s)
    if z['grazing']>2.e-6 or not z['free'].any():
        return
    edge = orientation(x,z,s[2])
    family,_ = model(x,z,edge,spectral)
    for radius in (.05,.001,1.e-5,1.e-7,1.e-9,1.e-11):
        d,_,length = family(radius)
        if length>1.e-17:
            yield 'tangent',retract(x,*s,d,z['free'])
    # A linearized near-face residual is only a trial direction.
    _,step = budget(x,s,z)
    amplitude = max(1.e-20,np.linalg.norm(step))
    for radius in (1.e-5,1.e-7,1.e-9,1.e-11):
        yield 'linear',retract(x,*s,step*(radius/amplitude),z['free'])


def optimize(item):
    x,s = load(item)
    d = diagnostics(x,s)
    near(d['side'],item['path'][-1]['side'])
    work = Counter(starts=0,steps=0,trials=0,capped=0,tested=0,blocked=0,higher_precision=0)
    result = []
    for j in range(STEPS):
        opts = [('incoming',s,d)]
        used = set()
        def add(label,t,refine):
            if not feasible(x,t):
                work['blocked'] += 1
                return
            entry = label+'-'+str(len(opts))
            opts.append((entry,t,diagnostics(x,t)))
            if not refine:
                return
            best,notes = search(x,t,cap=CAP)
            work['starts'] += 1
            work['steps'] += notes['steps']
            work['trials'] += notes['trials']
            work['capped'] += int(notes['reason']=='budget')
            opts.append((entry+'-optimized',best,diagnostics(x,best)))
        for name,t in pinned(x,s):
            key = tuple(t[2])
            if key not in used:
                used.add(key)
                work['tested'] += 1
                add(name,t,True)
        for name,t in close_steps(x,s):
            work['tested'] += 1
            add(name,t,False)
        prior = d['utility']
        (which,s,d),hp = assess(x,opts,work)
        gain = max(pivots(x,s,d)[1].values())
        result.append(dict(chosen=which,side=d['side'],probe=gain,
                           gain=d['utility']-prior,precise_gain=hp))
        if which=='incoming' or (gain<=CHANGE and d['side']<=TOL):
            break
    return dict(id=item['id'],seed=item['seed'],source=item['source'],why=item['why'],
                state=coordinates(s),path=result,work=dict(work))


def run(folder=BASE):
    return [optimize(item) for item in unresolved(folder)]


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--new',type=Path,help='folder with the four-pass states.json')
    opt = parser.parse_args()
    dest = opt.new or BASE
    result = run(dest)
    if opt.new:
        write(dest/'box.json',result)
    else:
        need(result==read(dest/'box.json'),'different trajectory')
    print('Additional box-aware checks:',len(result))
