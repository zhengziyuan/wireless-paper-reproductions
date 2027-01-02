"""Local correction of the power solution on its inferred active set."""
import numpy as np

from moments import norm2, outer
from power import TOL, lower, simplex

FACE_STEPS = 8
FACE_GAP = 2.e-13


def watts(problem, sol):
    if problem.mr is None:
        return norm2(sol['v']).ravel()
    return (sol['v']*problem.mr.power).ravel()


class Face:
    """Joint normalized primal and dual equations for a candidate stream support."""
    def __init__(self, problem, initial, minimum_watts=1.e-5):
        ch = problem.c
        p = watts(problem, initial)
        self.problem = problem
        self.stream = np.flatnonzero(p > minimum_watts)
        self.budget = np.flatnonzero(initial['rho'] > 1.e-9)
        self.sat, self.user = np.divmod(self.stream, ch.u)
        self.k = ch.u
        self.np = ch.u+len(self.budget)
        self.scale = ch.cfg.power
        self.initial = np.r_[initial['t'], initial['rho'][self.budget],
                             p[self.stream]/self.scale, initial['value']/(1.+initial['value'])]
        self.adequate = len(np.unique(self.user)) == ch.u and len(self.budget) > 0
        if self.adequate and problem.mr is None:
            # Cost matrices M_{i,l}. The beam denominator matrix is sum_l q_l M_{i,l}.
            H = problem.x.h[self.sat, self.user]
            self.signal = outer(H)/problem.n[self.user, None, None]
            B = np.zeros((ch.j, 1+ch.j, ch.n, ch.n), complex)
            B[:, 0] = ch.psi/ch.cfg.limit
            B[np.arange(ch.j), 1+np.arange(ch.j)] = np.eye(ch.n)/ch.cfg.power
            self.matrices = np.concatenate((problem.cov, B[:, self.budget]), axis=1)[self.sat]

    def prices(self, y):
        rho = np.zeros(1+self.problem.c.j)
        rho[self.budget] = y[self.k:self.np]
        return y[:self.k], rho

    def beam_jacobian(self, block, price, p):
        """Jacobian of aggregate (signal, total received powers, active resources)."""
        k, n = self.k, self.np
        if self.problem.mr is not None:
            return np.zeros((k+n,n))
        M = self.matrices
        v = block.direction[self.sat, self.user]
        R = np.einsum('l,alij->aij', price, M)
        Mv = (M@v[:,None,:,None])[...,0]
        dv = -np.linalg.solve(R, Mv.swapaxes(-1,-2)).swapaxes(-1,-2)
        # Differentiate the normalization of R^{-1}h on the real tangent space.
        dv -= v[:,None,:]*np.sum(v[:,None,:].conj()*dv,axis=-1,keepdims=True).real
        Sv = (self.signal@v[...,None])[...,0]
        J = np.zeros((k+n,n))
        ds = 2*np.sum(Sv[:,None,:].conj()*dv, axis=-1).real
        np.add.at(J, self.user, p[:,None]*ds)
        J[k:] = 2*np.einsum('a,alj,arj->lr',p,Mv.conj(),dv).real
        return J

    def equations(self, y, differentiate=True):
        """There is one redundant row by weak duality at equality."""
        k, n = self.k, self.np
        p = self.scale*y[n:-1]
        price = y[:n]
        xi = y[-1]
        block = self.problem.matrix(*self.prices(y))
        A = block.signal[self.stream]
        B = block.total[self.stream]
        D = np.column_stack((B,block.cost[self.stream][:,self.budget]))
        a = A@price[:k]
        b = D@price
        u = p@A
        v = p@D
        z = a/b
        w = u/(1.+v[:k])
        err = np.r_[z-xi, w-xi, v[k:]-1., price[:k].sum()-1., price[k:].sum()-1.]
        if not differentiate:
            return err
        i = len(p)
        J = np.zeros((len(err),len(y)))
        # At the best beam the derivative of its own priced ratio is tangent zero.
        J[:i,:n] = -z[:,None]*D
        J[:i,:k] += A
        J[:i,:n] /= b[:,None]
        J[:i+k,-1] = -1.
        J[i:i+n,n:-1] = self.scale*D.T
        J[i:i+k,n:-1] = self.scale*(A.T-w[:,None]*B.T)
        beam = self.beam_jacobian(block,price,p)
        J[i:i+n,:n] = beam[k:]
        J[i:i+k,:n] = beam[:k]-w[:,None]*beam[k:k+k]
        J[i:i+k] /= (1.+v[:k])[:,None]
        J[i:i+k,-1] = -1.
        J[-2,:k] = 1.
        J[-1,k:n] = 1.
        return err, J

    def correct(self):
        if not self.adequate:
            return None, 0, 'support'
        y = self.initial.copy()
        for it in range(FACE_STEPS):
            err, J = self.equations(y)
            if np.max(abs(err)) < 8.e-15:
                break
            delta = np.linalg.lstsq(J,-err,rcond=1.e-13)[0]
            y += delta
            if not np.isfinite(y).all() or min(y[:self.np]) < -1.e-12 or not 0 < y[-1] < 1:
                return None, it+1, 'price'
        if min(y[self.np:-1]) < -1.e-10:
            return None, it+1, 'power'
        t, rho = (simplex(z) for z in self.prices(y))
        block = self.problem.matrix(t,rho)
        p = np.zeros(len(block.signal))
        p[self.stream] = np.maximum(0.,self.scale*y[self.np:-1])
        if not p.sum() > 0:
            return None, it+1, 'power'
        # Recheck every stream and every budget, including the omitted ones.
        p = lower(block,p)[1]
        top = np.max(block.fractions(t,rho)[0])
        if not 0. < top < 1.:
            return None, it+1, 'upper'
        upper = float(top/(1.-top))
        problem, ch = self.problem, self.problem.c
        if problem.mr is None:
            v = block.direction*np.sqrt(p.reshape(ch.j,ch.u))[...,None]
            s, d, power, gt = problem.x.active(v)
        else:
            v = p.reshape(ch.j,ch.u)/problem.mr.power
            s, d, power, gt = problem.mr.metrics(v)
        sinr = s/d
        value = float(np.min(sinr))
        gap = (upper-value)/max(1.,upper)
        if not (-1.e-9 <= gap <= TOL and max(power) <= ch.cfg.power+1.e-7
                and gt <= ch.cfg.limit+1.e-8 and value > 0.):
            return None, it+1, 'check'
        return dict(t=t,rho=rho,v=v,upper=upper,value=value,sinr=sinr,
                    gt=float(gt),power=power,gap=gap,certified=True), it+1, 'pass'


def correct(problem, original):
    """A smaller gap is useful only with a feasible, comparable power design."""
    if original['certified'] and original['gap'] <= FACE_GAP:
        return original
    records = []
    seen = set()
    for threshold in (1.e-5, 1.e-12):
        f = Face(problem, original, threshold)
        key = tuple(f.stream)
        if key in seen:
            continue
        seen.add(key)
        try:
            candidate, n, status = f.correct()
        except (np.linalg.LinAlgError,FloatingPointError):
            candidate, n, status = None, 0, 'singular'
        saved = dict(watts=threshold, streams=len(key), iterations=n, status=status)
        records.append(saved)
        if candidate is None:
            continue
        saved.update(value=candidate['value'],upper=candidate['upper'])
        if (candidate['gap'] < original['gap']
                and candidate['value'] >= original['value']-5.e-13*max(1.,original['value'])):
            saved['status'] = 'adopt'
            break
        saved['status'] = 'keep'
    else:
        candidate = None
    audit = dict(lower=original['value'],upper=original['upper'], trials=records)
    return dict(original, **(candidate or {}), face=audit)


def jacobian_probe(problem, sol):
    """Directional difference test of all active nonlinear equations."""
    face = Face(problem,sol,1.e-12)
    if not face.adequate:
        raise ValueError('Jacobian test needs all users')
    y = face.initial
    e, J = face.equations(y)
    d = np.cos(.32*(np.arange(len(y))+1.))*np.maximum(abs(y), 1.e-4)
    eps = 1.e-5
    lo, hi = [face.equations(y+s*eps*d,False) for s in (-1.,1.)]
    truth = J@d
    err = abs(truth-(hi-lo)/(2*eps))
    relative = float(max(err/np.maximum(1.,abs(truth))))
    if not relative < 1.e-6:
        raise ValueError('active equations derivative')
    return dict(variables=len(y),equations=len(e),residual=float(max(abs(e))),
                maximum=float(max(err)),scaled=relative)
