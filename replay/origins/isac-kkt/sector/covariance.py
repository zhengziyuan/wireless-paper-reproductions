"""A homogeneous covariance program, exact beam recovery, and a lower bound."""
import numpy as np
from solid import NOISE, SUPPORT, ANGLE, vector, hermitian, port, need

TRACE = np.r_[np.ones(4), np.zeros(12)]
TOTAL = np.tile(np.eye(16), (1,3))


def policies(obj):
    # Real linear forms on the two data covariances and a sensing covariance.
    rows, names = [], []
    for i,h in enumerate(port(obj.link)):
        gamma = obj.entry['sinr'][i]
        if gamma > 0.:
            c = gamma / (1. + gamma)
            constraint = np.tile(-c*(h + NOISE*TRACE), (3,1))
            constraint[i] += h
            rows.append(constraint.ravel())
            names.append('user' + str(i+1))
    for i,(a,p) in enumerate(zip(obj.marked, obj.entry['marks'], strict=True)):
        if p > 0.:
            rows.append(np.tile(a-p*TRACE, 3))
            names.append('target' + str(i+1))
    L = np.asarray(rows).reshape(-1,48)
    need(len(L) and min(np.linalg.norm(L,axis=1)) > 1.e-16, 'nontrivial sensing and rate constraints')
    return L / np.linalg.norm(L,axis=1,keepdims=True), names


def slack(obj, w):
    q = obj.evaluate(w)
    return np.hstack([ (np.array(q[k])-obj.entry[k])/np.maximum(1.,obj.entry[k])
                       for k in ('sinr','marks')])


def recover(obj, x):
    """Preserve total port covariance and each user's desired power."""
    blocks = hermitian(x.reshape(3,16))
    roots, U = np.linalg.eigh(blocks)
    blocks = (U * np.maximum(roots, 0.)[:,None,:]) @ U.conj().transpose(0,2,1)
    S = blocks.sum(axis=0)
    data = np.zeros((4,2), complex)
    for i,h in enumerate(obj.link):
        v = blocks[i] @ h
        s = np.vdot(h, v).real
        if s > 1.e-28:
            data[:,i] = v / np.sqrt(s)
    a, Q = np.linalg.eigh(S-data@data.conj().T)
    extra = Q * np.sqrt(np.maximum(a, 0.))
    W = np.hstack((data, extra))
    need(np.linalg.norm(W) > 1.e-14, 'nonzero beam')
    return W / np.linalg.norm(W)


def restore(obj, W):
    """Remove rounding violations with minimum-norm tangential corrections."""
    A = np.vstack([obj.link, obj.spots])
    ref = np.array(obj.entry['sinr'] + obj.entry['marks'])
    levels = np.maximum(1.,ref)
    target = ref.copy()
    target[:2] = ref[:2]/(1.+ref[:2])
    W = W.copy()
    for _ in range(6):
        delta = slack(obj,W)
        if min(delta) >= -2.e-10:
            break
        y = A.conj() @ W
        J = A[:,:,None]*y[:,None,:]
        val = (abs(y)**2).sum(axis=1)
        for i in range(2):
            J[i] *= -target[i]
            J[i,:,i] += A[i]*y[i,i]
            val[i] = abs(y[i,i])**2-target[i]*(val[i]+NOISE)
        val[2:] -= ref[2:]
        J *= 2
        J -= (J.conj()*W).real.sum(axis=(1,2))[:,None,None] * W
        J = J.reshape(4,-1)
        H = np.hstack((J.real, J.imag))
        norm = np.maximum(np.linalg.norm(H,axis=1),1.e-14)
        live = (delta < 2.e-8) & (ref > 0.)
        if not live.any():
            break
        d = np.linalg.lstsq(H[live]/norm[live,None],
              (-val[live]+1.e-12*np.minimum(levels[live],norm[live]))/norm[live],rcond=1.e-12)[0]
        step = (d[:W.size]+1j*d[W.size:]).reshape(W.shape)
        if np.linalg.norm(step) > 1.e-3:
            break
        W += step
        W /= np.linalg.norm(W)
    return W


def lower_bound(obj, moments, proxy, multipliers):
    """Support the quadratic at any port vector, subtract nonnegative constraints."""
    L, _ = policies(obj)
    z = np.asarray(proxy)
    y = np.asarray(multipliers)
    need(z.shape == (16,) and y.shape == (len(L),) and min(y)>=0, 'dual witnesses')
    g = 2. * (moments.gram @ z - moments.focus) / SUPPORT
    Y = hermitian((np.tile(g, 3) - y@L).reshape(3,16))
    lam = float(np.linalg.eigvalsh(Y).min())
    error = 2.e-12*(1.+np.linalg.norm(g)+np.linalg.norm(y))
    # Cross and energy terms use different nodes. Let t be the optimum
    # fitted norm divided by sqrt(SUPPORT), so f*=1-t^2. Cauchy on band
    # nodes gives tr(Z)<=cap*t. The tangent gives t^2 <= d+k*t.
    cap = np.sqrt(ANGLE * SUPPORT) / moments.minimum
    d = max(0., float(z @ moments.gram @ z) / SUPPORT)
    k = max(error-lam, 0.) * cap
    bound = 1. - d - k
    if bound < 0.:
        # The positive root can exceed one. Never infer nonnegative
        # discrete error from a continuum least-squares inequality.
        t_max = .5*(k + np.hypot(k, 2.*np.sqrt(d)))
        bound = 1. - t_max*t_max
        cap *= t_max
    return dict(lower=float(bound), trace_limit=float(cap), minimum_dual=lam)


def embedding():
    """Map an orthonormal Hermitian vector to a real PSD-cone triangle."""
    H = hermitian(np.eye(16))
    A = np.concatenate((H.real, -H.imag), axis=2)
    B = np.concatenate((H.imag, H.real), axis=2)
    P = np.concatenate((A,B), axis=1)/np.sqrt(2.)
    j, i = np.tril_indices(8)
    R = P[:,i,j].T * np.where(i==j,1.,np.sqrt(2.))[:,None]
    need(np.max(abs(R.T @ R - np.eye(16))) < 1.e-12, 'embedding')
    return R


def solve(obj, moments, tol=1.e-10):
    """The solver dependency is only needed to generate a new candidate."""
    import clarabel as cone
    from scipy.sparse import csc_matrix
    L, names = policies(obj)
    M = moments.gram
    h = moments.focus
    lam = max(np.linalg.eigvalsh(M))
    hnorm = np.linalg.norm(h)
    need(lam > 0 and np.isfinite(hnorm), 'angular energy')
    if hnorm <= 1.e-16:
        # The two directional apertures can both face away from both windows.
        # Never normalize a zero linear term. At h=0 the optimal scale is
        # zero for every feasible beam. Even for tiny h, the supporting
        # inequality at zero still provides a valid numerical lower bound.
        proxy = np.zeros(16)
        y = np.zeros(len(L))
        info = lower_bound(obj, moments, proxy, y)
        label = 'ZeroFocus' if not np.any(h) else 'SmallFocus'
        info.update(proxy=proxy.tolist(), multipliers=y.tolist(), names=names,
                    solver=label, steps=0, adjustment=0.)
        return obj.original.copy(), info
    # z=(||h||/lam)*sum(u_i). The positive objective scaling leaves argmin unchanged.
    P = 2. * TOTAL.T @ (M/lam) @ TOTAL
    q = -2. * TOTAL.T @ (h/hnorm)
    A = np.vstack((-L, -np.kron(np.eye(3),embedding())))
    cones = [cone.NonnegativeConeT(len(L))] + [cone.PSDTriangleConeT(8) for _ in range(3)]
    opt = cone.DefaultSettings()
    opt.verbose = False
    opt.max_threads = 1
    opt.max_iter = 150
    opt.tol_gap_abs = opt.tol_gap_rel = opt.tol_feas = tol
    res = cone.DefaultSolver(csc_matrix(np.triu(P)), q, csc_matrix(A),
                             np.zeros(len(A)), cones, opt).solve()
    x = np.array(res.x)
    need(np.isfinite(x).all(), 'conic candidate')
    y = np.maximum(0., np.array(res.z[:len(L)])) * (hnorm / SUPPORT)
    u = recover(obj,x)
    v = restore(obj,u)
    scale = hnorm/lam
    proxy = TOTAL @ x * scale
    info = lower_bound(obj,moments,proxy,y)
    info.update(proxy=proxy.tolist(), multipliers=y.tolist(), names=names, solver=str(res.status),
                steps=int(res.iterations), adjustment=float(np.linalg.norm(u-v)))
    return v,info
