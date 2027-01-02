"""Guard the zero target-value branch of the fixed-direction power LP."""
from contextlib import contextmanager
import warnings

import numpy as np
from scipy.optimize import linprog, OptimizeWarning

CAP = 20
PRICE_TOL = 1.e-9


class PriceError(ValueError):
    """An invalid normalization or unusable last LP iterate."""


def require(valid, message):
    if not valid:
        raise PriceError(message)


@contextmanager
def strict():
    """Invalid arithmetic must be visible even if the caller muted NumPy warnings."""
    with warnings.catch_warnings(), np.errstate(divide='warn', invalid='warn', over='warn'):
        warnings.simplefilter('error', RuntimeWarning)
        yield


def result_record(answer):
    p, t, r, k = answer
    return dict(watts=p.tolist(), users=t.tolist(), resources=r.tolist(), steps=k)


class Prices:
    def __init__(self):
        self.case = 'test'
        self.calls = self.steps = self.positive = self.normalizations = 0
        self.small_negatives = 0
        self.worst_negative = self.max_dual_error = 0.
        self.skips, self.capped = [], []
        self.witness = None

    def clean(self, x):
        x = np.asarray(x, dtype=float)
        require(x.ndim == 1 and x.size and np.isfinite(x).all(), 'finite price vector')
        minimum = float(x.min())
        if minimum < 0.:
            require(minimum >= -PRICE_TOL, 'negative price outside solver tolerance')
            self.small_negatives += int(np.count_nonzero(x < 0.))
            self.worst_negative = min(self.worst_negative, minimum)
        return np.maximum(x, 0.)

    def simplex(self, raw):
        x = self.clean(raw)
        mass = x.sum()
        require(np.isfinite(mass) and mass > 0., 'zero or invalid price mass')
        self.normalizations += 1
        return x / mass

    def positive_prices(self, eta, user, resource):
        """A positive LP value requires both groups of prices to carry mass."""
        require(np.isfinite(eta) and eta > 0., 'positive LP value required')
        t, r = self.simplex(user), self.simplex(resource)
        error = max(abs(user.sum()-1.), abs(resource.sum()-eta)/max(1., eta))
        require(error <= 1.e-6, 'positive LP dual mass check')
        self.max_dual_error = max(self.max_dual_error, float(error))
        self.positive += 1
        return t, r

    def allocation(self, block, xi):
        """Use the original LP and positive-value update. Back off before division."""
        from power import lower

        self.calls += 1
        n, u = block.signal.shape
        j = block.cost.shape[1]
        require(np.all(block.cost.max(axis=1) > 0.), 'positive cost for each stream')
        weights = 1. / block.cost.max(axis=1)
        c = np.r_[np.zeros(n), -1.]
        D = np.zeros((u+j, n+1))
        D[:u, -1] = 1.
        D[u:, :-1] = block.cost.T * weights
        b = np.r_[np.zeros(u), np.ones(j)]
        initial = float(xi)
        first_event = len(self.skips)
        save = False
        for it in range(1, CAP+1):
            self.steps += 1
            require(np.isfinite(xi) and xi > 0., 'finite positive fractional target')
            D[:u, :-1] = (xi*block.total - block.signal).T * weights
            with warnings.catch_warnings():
                # This option goes to HiGHS. Do not filter numerical warnings.
                warnings.filterwarnings('ignore', 'Unrecognized options detected.*threads', OptimizeWarning)
                sol = linprog(c, D, b, method='highs-ds',
                              options=dict(threads=1, dual_feasibility_tolerance=PRICE_TOL,
                                           primal_feasibility_tolerance=PRICE_TOL))
            require(sol.success and np.isfinite(sol.x).all(), f'power LP status {sol.status}')
            eta = sol.x[-1]
            require(eta >= 0., 'negative LP value')
            dual = -sol.ineqlin.marginals
            if eta == 0.:
                # No derivative is needed for halving. Keep the raw masses for audit.
                prices = self.clean(dual)
                a, bsum = prices[:u].sum(), prices[u:].sum()
                kind = 'MR' if block.direction is None else 'AP'
                self.skips.append(dict(case=self.case, family=kind, call=self.calls,
                                       step=it, xi=float(xi), eta=float(eta),
                                       user_mass=float(a), resource_mass=float(bsum)))
                if self.witness is None and (a == 0. or bsum == 0.):
                    save = True
                    self.witness = dict(case=self.case, family=kind, call=self.calls,
                                        initial=initial, step=it, target=float(xi),
                                        signal=block.signal.tolist(), total=block.total.tolist(),
                                        cost=block.cost.tolist(), raw_prices=dual.tolist())
                require(it < CAP, 'zero LP value at iteration limit')
                xi *= .5
                continue

            x = weights*sol.x[:-1]
            t, rho = self.positive_prices(eta, dual[:u], dual[u:])
            if abs(eta-xi) < 1.e-10:
                break
            if it == CAP:
                # Keep the established provisional return. Certification is separate.
                self.capped.append(dict(case=self.case, call=self.calls,
                                        xi=float(xi), eta=float(eta)))
                break
            xi += (eta-xi)/(1. + x@(block.total@t))

        answer = lower(block, x)[1], t, rho, it
        for event in self.skips[first_event:]:
            event.update(stop=it, final_eta=float(eta))
        if save:
            self.witness['result'] = result_record(answer)
        return answer


    def stats(self):
        return dict(calls=self.calls, iterations=self.steps, positive=self.positive,
                    zero=len(self.skips), normalizations=self.normalizations,
                    capped=self.capped, tiny_negative_components=self.small_negatives,
                    most_negative=self.worst_negative, maximum_dual_mass_error=self.max_dual_error)

    @contextmanager
    def installed(self):
        """Bind only inside a dedicated single-process run. Restore even on failure."""
        import power
        import wave_prices

        old = (power.allocation, power.simplex)
        require(wave_prices.allocation is old[0] and wave_prices.simplex is old[1]
                and old[0].__module__ == 'power' and old[1].__module__ == 'power',
                'expected unmodified transmission solver')
        # power.solve resolves these names at call time. wave_prices.certify
        # uses its own pair of imported references.
        power.allocation = wave_prices.allocation = self.allocation
        power.simplex = wave_prices.simplex = self.simplex
        try:
            with strict():
                yield self
        finally:
            power.allocation, power.simplex = old
            wave_prices.allocation, wave_prices.simplex = old
