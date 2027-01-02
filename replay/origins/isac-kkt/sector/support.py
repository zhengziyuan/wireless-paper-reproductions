"""Independent correlation bounds. No new beam or visibility decision is made."""
import argparse
import json
from pathlib import Path

import numpy as np
from solid import ANGLE, HERE, SUPPORT, Moments, hermitian, need, vector
from covariance import policies, embedding
from redesign import read, input_at, extract


class Support:
    def __init__(self, obj, moments):
        self.L, self.names = policies(obj)
        self.M = moments.gram
        self.b = moments.focus
        self.C = hermitian(moments.total)
        self.bound = np.sqrt(ANGLE * SUPPORT)
        self.cap = self.bound / moments.minimum
        self.floor = np.sqrt(SUPPORT / np.linalg.eigvalsh(self.M)[-1])
        self.eye = np.eye(4)
        self.best = None
        self.alternate = None

    def measure(self, name, v, weights):
        v, y = np.asarray(v,float), np.asarray(weights,float)
        need(v.shape==(16,) and y.shape==(len(self.L),) and np.all(y>=0), 'support shape')
        g = 2.*(self.M@v-self.b)/SUPPORT
        Y = hermitian((np.tile(g,3) - y@self.L).reshape(3,16))
        err = 2.e-12*(1.+np.linalg.norm(g)+np.linalg.norm(y))
        lam = np.linalg.eigvalsh(Y).min()-err
        # If the coefficient matrices are strictly positive, we may
        # subtract their minimum eigenvalue times a LOWER trace bound.
        loss = max(-lam*self.cap, -lam*self.floor)
        m = np.linalg.solve(self.C, self.eye)
        # A second estimate uses the full-band integral instead of trace.
        Q = np.linalg.cholesky(m)
        transformed = Q.conj().T@(Y-err*self.eye)@Q
        allowance = 2.e-12*(1.+np.linalg.norm(transformed))
        low = np.linalg.eigvalsh(transformed).min()-allowance
        loss = min(loss, max(0.,-low)*self.bound)
        norm = np.sqrt(max(0.,float(v@self.M@v)/SUPPORT))
        upper = max(0.,norm+loss/2.)
        lower = 1.-upper**2
        need(np.isfinite(lower), 'support value')
        if self.best is None or self.best['lower'] < lower:
            self.best = dict(lower=float(lower), method=name, proxy=v.tolist(), weights=y.tolist(),
                norm=float(norm), correction=float(loss/2), margin=float(lam))

    def along(self, name, ray):
        """Find price suggestions on the ray using three small PSD cones."""
        from scipy.sparse import csc_matrix
        import clarabel as cone
        norm = np.sqrt(max(0.,float(ray@self.M@ray)/SUPPORT))
        if norm < 1.e-18:
            return
        direction = ray/norm
        g = 2.*(self.M@direction)/SUPPORT
        # lambda*g - 2*b/A - sum y_j L_j must be positive semidefinite.
        G = np.column_stack((np.tile(g,3),-self.L.T))
        h = np.tile(2.*self.b/SUPPORT,3)
        R = np.kron(np.eye(3),embedding())
        n = G.shape[1]
        A = np.vstack((-np.eye(n),-R@G))
        b = np.r_[np.zeros(n),-R@h]
        cones = [cone.NonnegativeConeT(n)] + [cone.PSDTriangleConeT(8) for _ in range(3)]
        opt = cone.DefaultSettings()
        opt.verbose = False
        opt.max_threads = 1
        opt.max_iter = 150
        opt.tol_gap_abs = opt.tol_gap_rel = opt.tol_feas = 1.e-11
        result = cone.DefaultSolver(csc_matrix((n,n)),np.eye(n)[0],csc_matrix(A),b,cones,opt).solve()
        z = np.maximum(0.,np.array(result.x))
        if np.isfinite(z).all():
            self.measure(name, z[0]*direction, z[1:])
            self.polish(name+'+adjust',direction,z,G,h)

    def free(self):
        """Allow the supporting plane to vary in every resolved direction.

        Write v = Q diag(sqrt(A/e)) p on the positive eigenvectors of M.
        Then d = p' p. Minimize d under the three coefficient-matrix
        inequalities, with nonnegative weights. Null directions and tiny
        eigenvalues can be omitted: any proposed v is checked on full M.
        Dual cone variables give a suggested beam via rank recovery.
        """
        from scipy.sparse import csc_matrix
        import clarabel as cone
        e, Q = np.linalg.eigh(self.M)
        keep = e > 1.e-13 * e[-1]
        X = Q[:,keep]*np.sqrt(SUPPORT/e[keep])
        r = X.shape[1]
        n = r+len(self.L)
        G = np.column_stack((np.tile(2.*(self.M@X)/SUPPORT,(3,1)),-self.L.T))
        h = np.tile(2.*self.b/SUPPORT,3)
        E = np.kron(np.eye(3),embedding())
        lhs = np.vstack((-np.eye(n)[r:],-E@G))
        rhs = np.r_[np.zeros(n-r),-E@h]
        cones = [cone.NonnegativeConeT(n-r)] + [cone.PSDTriangleConeT(8) for _ in range(3)]
        opt = cone.DefaultSettings()
        opt.verbose = False
        opt.max_threads = 1
        opt.max_iter = 200
        opt.tol_gap_abs = opt.tol_gap_rel = opt.tol_feas = 1.e-11
        P = np.diag(np.r_[2.*np.ones(r),np.zeros(n-r)])
        ans = cone.DefaultSolver(csc_matrix(P),np.zeros(n),csc_matrix(lhs),rhs,cones,opt).solve()
        x = np.array(ans.x)
        if np.isfinite(x).all():
            self.measure('free-normal',X@x[:r],np.maximum(0.,x[r:]))
        z = E.T@np.array(ans.z)[n-r:]
        if np.isfinite(z).all() and np.sum(z.reshape(3,16)[:,:4])>1.e-12:
            self.alternate = z

    def polish(self, name, direction, z, G, h):
        # Use a local affine eigenvalue approximation to improve the
        # coefficient matrices. A failed suggestion cannot weaken the bound.
        from scipy.optimize import minimize
        T = hermitian(G.T.reshape(len(z),3,16))
        def faces(x):
            Y = hermitian((G@x-h).reshape(3,16))
            d,V = np.linalg.eigh(Y)
            v = V[:,:,0]
            J = (v.conj()[None] * (T@v[None,:,:,None])[...,0]).sum(axis=-1).real
            return d[:,0],J.T
        bounds = [(0.,None)]*len(z)
        res = minimize(lambda x:x[0], z, jac=lambda x:np.eye(len(x))[0], method='SLSQP',
             bounds=bounds, constraints=[dict(type='ineq',fun=lambda x:faces(x)[0],
             jac=lambda x:faces(x)[1])],options={'maxiter':100,'ftol':1.e-13})
        w = np.maximum(res.x,0.)
        if np.isfinite(w).all():
            self.measure(name, w[0]*direction, w[1:])


def recompute(item, state, improve=True):
    obj = extract(state)
    rule = Moments(**item['moments'])
    problem = Support(obj, rule)
    for n,t in enumerate(item['trials']):
        problem.measure('trial-'+str(n),t['proxy'],t['multipliers'])
    error = item['result']['error']
    if improve and error-problem.best['lower']>5.e-7:
        v = np.array(problem.best['proxy'])
        W = np.array(item['design'][0])+1j*np.array(item['design'][1])
        actual = vector(W.reshape(4,6)@W.reshape(4,6).conj().T)
        problem.along('trial-ray',v)
        problem.along('beam-ray',actual)
        if error-problem.best['lower']>3.e-7:
            problem.free()
    return problem


def finish(item,problem):
    out = problem.best
    bound = max(out['lower'],item['lower'])
    gap = item['result']['error']-bound
    need(gap>=-1.e-6,'strong bound')
    return dict(id=item['id'],seed=item['seed'],prior=item['gap'], residual=gap,
                combined=bound, **out)


def entries(count):
    for first in range(0,count,10):
        group = read(HERE/'results'/f'rec-{first:03d}.json')
        need(len(group)==10,'batch')
        for j,row in enumerate(group,first):
            state = input_at(j)
            need((row['id'],row['seed'])==(state['id'],state['seed']),'state')
            yield row,state


def solve_all(count=600):
    return [finish(r,recompute(r,state)) for r,state in entries(count)]
