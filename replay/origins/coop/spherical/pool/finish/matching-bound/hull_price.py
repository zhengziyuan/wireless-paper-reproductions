"""Find useful dual prices. Neither LP success nor a leaf limit proves the result."""
import warnings
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from gain_box import GainBox, require


def simplex(x):
    v = np.maximum(0., x)
    require(v.sum() > 0., 'positive mass')
    return v/v.sum()


class Hull(GainBox):
    def linear_price(self, assign, guess):
        A, B = self.linear(assign)
        R = self.R
        scale = 1./R.max(axis=1)
        high, lower = np.inf, 0.
        best = None
        c = np.r_[np.zeros(self.k+self.j+1), 1.]
        bounds = [(0., 1.)]*(self.k+self.j+1)+[(None, None)]
        for _ in range(14):
            I = np.column_stack((A-guess*B, -guess*R))*scale[:, None]
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore', 'Unrecognized options detected.*threads', OptimizeWarning)
                lp = linprog(c, np.column_stack((I, -np.ones(self.rows))), np.zeros(self.rows),
                             self.simplexes, np.ones(2), bounds, method='highs-ds',
                             options=dict(primal_feasibility_tolerance=1.e-9,
                                          dual_feasibility_tolerance=1.e-9, threads=1))
            require(lp.success, ('linear price LP', lp.message))
            self.solved += 1
            lam, rho = simplex(lp.x[:self.k]), simplex(lp.x[self.k:-1])
            nominal = B@lam + R@rho
            require(min(nominal) > 0., "positive stream prices")
            upper = float(np.max((A@lam)/nominal))
            q = np.maximum(0., -lp.ineqlin.marginals)*scale
            q /= np.max(R.T@q)
            value = float(np.min((A.T@q)/(1.+B.T@q)))
            if upper < high:
                high, best = upper, dict(beta=upper, user=lam, resource=rho, x=q, assignment=assign)
            lower = max(lower, value)
            if high-lower <= 1.e-7*high:
                break
            test = float((q@(A@lam))/(q@nominal))
            guess = test if lower < test < high else .5*(lower+high)
        require(high >= lower-1.e-7, 'power bracket')
        return best

    def split(self, leaf):
        fixed = leaf['assignment']
        x = leaf['x']
        q = x.reshape(self.j, self.k, self.m)
        pos = (q*self.coeff).sum(axis=-1)
        neg = leaf['beta']*np.einsum('jkd,jkdi->ji', q, self.c)
        lam = leaf['user']
        lower, upper = self.extrema(fixed)
        losses = []
        projected = []
        for i, ids in enumerate(fixed):
            values = self.points[i][ids]
            loss = ((upper[:,i]-values)*pos[:,i]+(values-lower[:,i])*neg[:,i]).sum(axis=1)
            k = int(np.argmin(loss))
            projected.append(ids[k:k+1])
            losses.append(lam[i]*loss[k])
        a, b = self.linear(projected)
        close = float(np.min((a.T@x)/(1.+b.T@x)))
        i = int(np.argmax(losses))
        if losses[i] < 1.e-13:
            return None, close
        ids = fixed[i]
        values = self.points[i][ids]
        record = -1.
        parts = None
        for k in range(self.j):
            perm = np.argsort(values[:, k], kind='stable')
            v = values[perm]
            # Loss of a sub-box relative to its parent.
            def loss(w):
                high = np.maximum.accumulate(w, axis=0)[:-1]
                low = np.minimum.accumulate(w, axis=0)[:-1]
                return (upper[:,i]-high)@pos[:,i]+(low-lower[:,i])@neg[:,i]
            l, r = loss(v), loss(v[::-1])[::-1]
            benefit = np.minimum(l,r)+.02*np.maximum(l,r)
            k1 = int(np.argmax(benefit))
            if benefit[k1] > record:
                record = benefit[k1]
                parts = [ids[perm[:k1+1]], ids[perm[k1+1:]]]
        return (i, parts), close

    def search(self, init=1., cap=256):
        root = self.linear_price(self.every, init)
        leaves = [root]
        best = 0.
        order = []
        while len(leaves) < cap:
            open_leaf = max(leaves, key=lambda row: row['beta'])
            pos, lower = self.split(open_leaf)
            best = max(best, lower)
            order.append(open_leaf['beta'])
            if open_leaf['beta'] <= best*(1.+5.e-6) or pos is None:
                break
            i, parts = pos
            leaves = [leaf for leaf in leaves if leaf is not open_leaf]
            for subset in parts:
                assigned = list(open_leaf['assignment'])
                assigned[i] = subset
                branch = self.linear_price(tuple(assigned), open_leaf['beta'])
                leaves.append(branch)
        return leaves, order, best
