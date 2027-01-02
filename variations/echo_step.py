"""Endpoint reduction and a local epigraph Newton check at fixed positions."""
import math
from cmath import exp


def endpoints(probes):
    """Use exact rational arithmetic on the supplied field-power samples."""
    points = sorted(probes,key=lambda u:(u[1],u[2]))
    a,b = points[0],min((p for p in points if p[1]==points[-1][1]),key=lambda p:p[2])
    assert a[1]<b[1] and min(a[2],b[2])>0
    def chord(z):
        return (a[2]*(b[1]-z)+b[2]*(z-a[1]))/(b[1]-a[1])
    relative = [y/chord(z)-1 for _,z,y in points if a[1]<z<b[1]]
    data = dict(used=all(q>=0 for q in relative),interior_knots=len(relative),
                relative_margin=float(min(relative)) if relative else None,
                ends=[[k,float(z),float(y)] for k,z,y in (a,b)])
    return data


def _derivatives(x,mu,idx,A,design,hessian):
    """Gradient and (optionally) the weighted phase Hessian, in radians."""
    import numpy as np
    z,y = design
    weights = mu.reshape(9,2)
    phase = np.exp(1j*x)
    W = np.broadcast_to(phase[:400],(9,400)).copy()
    W[np.arange(9)[:,None],idx] *= phase[400:]
    L = np.empty((9,2))
    J = np.empty((9,2,656))
    H = np.zeros((656,656)) if hessian else None
    for k in range(9):
        parts = W[k]*A
        B = np.hstack((parts,parts[:,idx[k]]))
        F = parts.sum(axis=1)
        G = abs(F)**2
        interference = G.copy()
        interference[k] = 0.
        D = z+interference@interference
        L[k] = np.log(D/y)-2.*np.log(G[k])
        g = -2.*(F.conj()[:,None]*B).imag
        gI = 2.*(interference@g)
        J[k] = gI[None,:]/D[:,None] - 2.*g[k]/G[k]
        if not hessian:
            continue
        s = weights[k].sum()
        t = np.sum(weights[k]/D)
        # Rank terms from the outer logarithms and squaring the received power.
        H += (2.*s/G[k]**2)*np.outer(g[k],g[k])
        H -= np.sum(weights[k]/D**2)*np.outer(gI,gI)
        gi = g.copy()
        gi[k] = 0.
        H += 2.*t*(gi.T@gi)
        # Remaining term is the weighted sum of Hessians of |F_i|^2.
        w = 2.*t*interference
        w[k] = -2.*s/G[k]
        H += 2.*(B.real.T@(w[:,None]*B.real)+B.imag.T@(w[:,None]*B.imag))
        diag = -2.*((w*F.conj())@parts).real
        fix = np.arange(400)
        free = np.arange(400,656)
        H[fix,fix] += diag
        H[free,free] += diag[idx[k]]
        H[free,idx[k]] += diag[idx[k]]
        H[idx[k],free] += diag[idx[k]]
    return L.ravel(),J.reshape(18,656),None if H is None else (H+H.T)*.5


def _test(fun,x,mu):
    import numpy as np
    _,J,H = fun(x,mu,True)
    rng = np.random.default_rng(6421)
    gj = gh = 0.
    h = 5.e-6
    for _ in range(3):
        d = rng.standard_normal(656)
        d /= np.linalg.norm(d)
        v,Jv,_ = fun(x+h*d,mu,False)
        u,Ju,_ = fun(x-h*d,mu,False)
        gj = max(gj,float(np.max(abs((v-u)/(2.*h)-J@d))))
        gh = max(gh,float(np.max(abs(mu@(Jv-Ju)/(2.*h)-H@d))))
    if not (gj<2.e-5 and gh<2.e-5):
        raise ValueError('endpoint derivatives')
    return [gj,gh]


def refine(model,source,info):
    import numpy as np
    z,y = np.array([p[1:] for p in info['ends']]).T
    stops = source['proof']['stops']
    idx = model.idx[stops]
    def evaluate(x,mu,hess=False):
        return _derivatives(x,mu,idx,model.A,(z,y),hess)
    def system(x,mu,t,hess=False):
        L,J,H = evaluate(x,mu,hess)
        # Fix first-layer phase zero relative to its value at entry.
        residual = np.r_[mu@J[:,1:],1.-mu.sum(),L-t]
        return L,J,H,residual

    x = np.asarray(source['phase'])
    mu = np.full(18,1./18.)
    L,J,_ = evaluate(x,mu)
    # Least-squares multiplier fit on the affine hyperplane sum(mu)=1.
    a = np.linalg.lstsq((J[:-1]-J[-1]).T,-J[-1],rcond=1.e-12)[0]
    mu = np.r_[a,1.-a.sum()]
    t = float(np.max(L))
    checks = _test(evaluate,x,mu)
    trace = []
    reason = 'budget'
    for _ in range(16):
        L,J,H,r = system(x,mu,t,True)
        old = np.linalg.norm(r)
        rec = dict(residual=float(old),max_gap_db=float(10.*L.max()/np.log(10.)),
                   min_price=float(mu.min()),step=0.)
        trace.append(rec)
        if old<1.e-10:
            reason = 'residual'
            break
        mat = np.zeros((674,674))
        mat[:655,:655] = H[1:,1:]
        mat[656:,:655] = J[:,1:]
        mat[:655,656:] = J[:,1:].T
        mat[655,656:] = mat[656:,655] = -1.
        try:
            delta = np.linalg.solve(mat,-r)
        except np.linalg.LinAlgError:
            reason = 'singular'
            break
        dx,dt,dm = np.r_[0.,delta[:655]],delta[655],delta[656:]
        if not np.isfinite(delta).all():
            reason = 'singular'
            break
        scale = min(1.,.7/max(1.e-30,float(max(abs(dx)))))
        for _ in range(14):
            rr = system(x+scale*dx,mu+scale*dm,t+scale*dt)[-1]
            if np.linalg.norm(rr)<(1.-.0001*scale)*old:
                rec['step'] = scale
                x,mu,t = x+scale*dx,mu+scale*dm,t+scale*dt
                break
            scale *= .5
        else:
            reason = 'line_search'
            break
    L,J,H,r = system(x,mu,t,True)
    # Feasible tangent to all active epigraph constraints, common phase removed.
    R = J[1:,1:]-J[:1,1:]
    Q = np.linalg.qr(R.T,mode='complete')[0][:,17:]
    smallest = float(np.linalg.svd(R,compute_uv=False)[-1])
    reduced = Q.T@(H[1:,1:]@Q)
    eigen = np.linalg.eigvalsh((reduced+reduced.T)*.5)
    result = dict(derivative_error=checks,phase=x.tolist(),multipliers=mu.tolist(),level=float(t),
             trace=trace,reason=reason,min_singular=smallest,tangent_min=float(eigen[0]),
             negative=int(np.sum(eigen < -1.e-9)),residual=float(np.linalg.norm(r)))
    echo = abs(model.response(*model.angles(x)))**4
    return result,echo.tolist()


def assess(result,gap_db,reference_db):
    """Keep an attainable improvement. Report the independent optimality tests."""
    ok = (result['residual']<1.e-8 and min(result['multipliers'])>1.e-8
          and result['min_singular']>1.e-8)
    result.update(gap_db=gap_db,retained=bool(gap_db<reference_db),
                  first_order=bool(ok),positive_tangent=bool(ok and result['tangent_min']>1.e-9))


def _diagnose(x,stops,info,mu,level):
    """Separate implementation of the active equations, without array libraries."""
    A = []
    for el in [30.,50.,70.]:
        for az in [0.,45.,90.]:
            e = math.sin(math.radians(el))*2.*math.pi/3.
            a = math.radians(az)
            A.append([exp(1j*e*(math.cos(a)*(i//20)+math.sin(a)*(i%20))) for i in range(400)])
    phi = [exp(1j*a) for a in x]
    grad = [0.]*656
    primal = []
    for k,stop in enumerate(stops):
        idx = [20*(stop//5+i//16)+stop%5+i%16 for i in range(256)]
        w = phi[:400]
        for i,b in zip(idx,phi[400:],strict=True):
            w[i] *= b
        parts = [[wi*ai for wi,ai in zip(w,row,strict=True)] for row in A]
        f = list(map(sum,parts))
        d = [abs(t)**2 for t in f]
        I = sum(power**2 for j,power in enumerate(d) if j!=k)
        coefficients = [0.]*9
        for n,(_,z,y) in enumerate(info['ends']):
            primal.append(math.log((I+z)/(y*d[k]**2))-level)
            for j in range(9):
                v = -2./d[k] if j==k else 2.*d[j]/(I+z)
                coefficients[j] += mu[2*k+n]*v
        g = [-2.*sum(c*(b.conjugate()*a).imag for c,b,a in zip(coefficients,f,column,strict=True))
             for column in zip(*parts,strict=True)]
        for j,v in enumerate(g):
            grad[j] += v
        for i,j in enumerate(idx):
            grad[400+i] += g[j]
    return math.sqrt(sum(u*u for u in grad[1:]+[1.-sum(mu)]+primal))


def verify(result,source,info,gap):
    def check(v):
        if not v:
            raise ValueError('endpoint refinement')
    check(len(result['phase'])==656 and len(result['multipliers'])==18)
    check(result['reason'] in ('residual','budget','singular','line_search'))
    check(len(result['derivative_error'])==2 and
          all(0<=v<2.e-5 for v in result['derivative_error']))
    trail = result['trace']
    check(1<=len(trail)<=16 and all(0.<=t['step']<=1. and t['residual']>=0. for t in trail))
    check(all(a['residual']>b['residual'] and a['step']>0. for a,b in zip(trail,trail[1:])))
    check(result['negative'] in range(639) and result['min_singular']>=0. and
          (result['tangent_min'] < -1.e-9)==(result['negative']>0))
    check(result['residual']>=0. and result['phase'][0]==source['phase'][0])
    r = _diagnose(result['phase'],source['proof']['stops'],info,result['multipliers'],result['level'])
    check(math.isclose(r,result['residual'],rel_tol=2.e-6,abs_tol=1.e-8))
    if result['reason']=='residual':
        check(r<2.e-8 and result['residual']<1.e-10)
    check(math.isclose(gap,result['gap_db'],rel_tol=1.e-8,abs_tol=1.e-7))
    copy = result.copy()
    assess(copy,result['gap_db'],source['proof']['worst_db'])
    check(copy==result)


def _project(x,at):
    """Restore the 17 active differences without changing the phase gauge."""
    import numpy as np
    x = x.copy()
    for count in range(10):
        L,J = at(x)
        d = L[1:]-L[0]
        if max(abs(d))<5.e-14:
            return x,count
        A = J[1:,1:]-J[0,1:]
        update,_,rank,_ = np.linalg.lstsq(A,-d,rcond=1.e-11)
        if rank<17 or np.linalg.norm(update)>.5:
            break
        x[1:] += update
    return None,count


def _ball(eig,h,radius):
    """Solve a diagonal trust-region model including a negative-curvature case."""
    import numpy as np
    lo = max(0.,-float(eig[0]))+1.e-14
    def direction(t):
        return -h/(eig+t)
    v = direction(lo)
    if np.linalg.norm(v)<=radius:
        if eig[0]<0.:
            sign = -1. if h[0]>0 else 1.
            v[0] = sign*math.sqrt(max(0.,radius**2-v[1:]@v[1:]))
        return v
    hi = lo+float(np.linalg.norm(h))/radius+1.e-13
    for _ in range(60):
        mid = (lo+hi)*.5
        if np.linalg.norm(direction(mid))>radius:
            lo = mid
        else:
            hi = mid
    return direction(hi)


def continue_search(model,source,info):
    """Independently return to the balanced manifold from the saved smooth design."""
    import numpy as np
    z,y = np.array([p[1:] for p in info['ends']]).T
    idx = model.idx[source['proof']['stops']]
    def evaluate(x,mu,hess=True):
        return _derivatives(x,mu,idx,model.A,(z,y),hess)
    def at(x):
        return evaluate(x,np.zeros(18),False)[:2]
    start = np.asarray(source['phase'])
    x,corrections = _project(start,at)
    if x is None:
        return dict(status='projection')
    trace = []
    radius = .5
    factor = 10./math.log(10.)
    for step in range(49):
        L,J = at(x)
        B = J[1:,1:]-J[0,1:]
        mu1,_,rank,singular = np.linalg.lstsq(B.T,-J[0,1:],rcond=1.e-11)
        if rank!=17:
            return dict(status='rank')
        mu = np.r_[1.-mu1.sum(),mu1]
        Q = np.linalg.qr(B.T,mode='complete')[0][:,17:]
        g = mu@J[:,1:]
        H = evaluate(x,mu)[2]
        reduced = Q.T@(H[1:,1:]@Q)
        eig,U = np.linalg.eigh((reduced+reduced.T)*.5)
        norm = float(np.linalg.norm(g))
        worst = float(L.max())
        record = dict(radius=radius,grad=norm,tangent_min=float(eig[0]),
                      gap_db=worst*factor,min_price=float(mu.min()))
        trace.append(record)
        if norm<1.e-10 and eig[0]>1.e-9:
            reason = 'residual'
            break
        if step==48 or radius<1.e-7:
            reason = 'budget' if step==48 else 'radius'
            break
        h = (g@Q)@U
        v = _ball(eig,h,radius)
        predicted = float(-v@(h+.5*eig*v))
        if not predicted>1.e-16:
            reason = 'roundoff'
            break
        tangent = Q@(U@v)
        q,nfix = _project(x+np.r_[0.,tangent],at)
        record.update(predicted=predicted,restoration=nfix,accepted=False)
        if q is None:
            radius *= .25
            continue
        true = worst-float(max(at(q)[0]))
        rel = true/predicted
        record.update(actual=true,ratio=rel)
        if rel<.25:
            radius *= .25
        elif rel>.75 and np.linalg.norm(v)>.9*radius:
            radius = min(2.,2.*radius)
        if rel>.05:
            x = q
            record['accepted'] = True
    rr = np.r_[g,1.-mu.sum(),L-worst]
    result = dict(status='computed',reason=reason,trace=trace,initial_projection=corrections,
             level=worst,phase=x.tolist(),multipliers=mu.tolist(),
             tangent_min=float(eig[0]),negative=int(np.sum(eig<-1.e-9)),
             min_singular=float(singular[-1]),residual=float(np.linalg.norm(rr)),
             derivative_error=_test(evaluate,x,mu))
    echo = abs(model.response(*model.angles(x)))**4
    return dict(status='computed',record=result,echo=echo.tolist())


def verify_continuation(result,source,info,gap):
    def check(v):
        if not v:
            raise ValueError('trust-region continuation')
    check(result['reason'] in ('residual','budget','radius','roundoff'))
    check(len(result['phase'])==656 and len(result['multipliers'])==18)
    check(len(result['derivative_error'])==2 and
          all(0<=v<2.e-5 for v in result['derivative_error']))
    check(result['initial_projection'] in range(10))
    path = result['trace']
    check(1<=len(path)<=49 and (result['reason']!='budget' or len(path)==49))
    check(result['min_singular']>0. and result['negative'] in range(639))
    check((result['tangent_min'] < -1.e-9)==(result['negative']>0))
    factor = 10./math.log(10.)
    for t,u in zip(path,path[1:]):
        check(0.<t['radius']<=2. and t['predicted']>0. and t['restoration'] in range(10))
        if 'ratio' in t:
            check(abs(t['actual']/t['predicted']-t['ratio'])<1.e-9)
            check(t['accepted']==(t['ratio']>.05))
        else:
            check(not t['accepted'])
        improvement = t['actual']*factor if t['accepted'] else 0.
        check(abs(t['gap_db']-u['gap_db']-improvement)<1.e-7)
    check(abs(gap-path[-1]['gap_db'])<1.e-7 and
          abs(result['tangent_min']-path[-1]['tangent_min'])<1.e-10)
    r = _diagnose(result['phase'],source['proof']['stops'],info,result['multipliers'],result['level'])
    check(result['phase'][0]==source['phase'][0] and abs(gap-result['gap_db'])<1.e-7)
    check(math.isclose(r,result['residual'],rel_tol=2.e-6,abs_tol=1.e-8))
    copy = result.copy()
    assess(copy,result['gap_db'],min(source['proof']['worst_db'],source['correction']['proof']['worst_db']))
    check(copy==result)
