"""Check every proposed phase support by an integer Gram residual test."""
from exact_mr import I, S, SIZE, M, TRI, ZERO, require, times

DEN = 1 << 88
UNIT = S//DEN


def atom(x):
    require(type(x) is int and abs(x) <= DEN**2, 'signed witness coordinate')
    return I(x*UNIT, x*UNIT)


def positive(a):
    """Prove the true Hermitian matrix is positive definite.

    L is an integer candidate Cholesky factor in units 1/S. It need not
    be an accurate factor. The proof checks the residual in units 1/S^2.
    """
    require(len(a) == len(TRI), 'triangle length')
    from math import isqrt
    top = max(a[i*(i+3)//2][0].hi for i in range(SIZE))
    require(top > 0, 'positive diagonal required')
    # Reserve the full row width and the worst possible integer-division
    # error. Then check actual residuals again below, with no tolerances.
    maximum = isqrt(top*S)
    margin = [1]*SIZE
    for (r, t), (i, j) in zip(a, TRI, strict=True):
        if i != j:
            guard = S*(r.hi-r.lo+t.hi-t.lo)+2*maximum
            margin[i] += guard
            margin[j] += guard
    slack = [0]*SIZE
    rows = []
    for i in range(SIZE):
        left = i*(i+1)//2
        row = []
        for j in range(i):
            # Accumulate L[i,:j] times the conjugate of L[j,:j].
            x = y = 0
            for (aa, bb), (cc, dd) in zip(row, rows[j]):
                x += aa*cc+bb*dd
                y += bb*cc-aa*dd
            r, t = a[left+j]
            pivot = rows[j][-1][0]
            u = (((r.lo+r.hi)//2)*S-x)//pivot
            v = (((t.lo+t.hi)//2)*S-y)//pivot
            row.append((u, v))
            x += u*pivot
            y += v*pivot
            # |residual| <= |real residual| + |imaginary residual|.
            error = max(x-r.lo*S, r.hi*S-x)+max(y-t.lo*S, t.hi*S-y)
            slack[i] -= error
            slack[j] -= error
        r, t = a[left+i]
        require(t.lo <= 0 <= t.hi, 'real diagonal')
        rem = r.lo*S-sum(x*x+y*y for x, y in row)
        require(rem > margin[i], ('insufficient diagonal', i, rem, margin[i]))
        pivot = isqrt(rem-margin[i])
        require(pivot > 0, 'positive pivot')
        slack[i] += rem-pivot*pivot
        rows.append(row+[(pivot, 0)])
    require(min(slack) > 0, 'strictly diagonally dominant residual')
    return min(slack)


def matrix(a, b, beta, intercept, tail):
    """beta*B - A + diag(intercept-sum(tail), tail)."""
    if b is None:
        require(beta.lo == beta.hi == 0, 'no denominator matrix')
    require(len(tail) == M and len(a) == len(TRI), 'support shape')
    diag = [intercept-sum(tail)]+tail
    h = []
    for z, (i, j) in enumerate(TRI):
        u, v = a[z]
        if b is None:
            x, y = -u, -v
        else:
            r, t = b[z]
            x, y = beta*r-u, beta*t-v
        h.append((x+diag[i] if i == j else x, y))
    return h


class Ledger:
    """A proposal may supply any integral entries, never the verdict."""
    def __init__(self, rows, maker=None):
        require(type(rows) is list, 'support records')
        self.rows = rows
        self.index = self.verified = self.skipped = 0
        self.min_slack = None
        self.maker = maker

    def claim(self, a, b=None, mode='absolute', floor=None, hint=None, zero_ok=False):
        if self.maker is not None:
            self.rows.append(self.maker(a, b, mode, floor, hint, zero_ok))
        require(self.index < len(self.rows), 'missing support witness')
        packet = self.rows[self.index]
        self.index += 1
        require(type(packet) is list, 'support row')
        if not packet:
            # Permitted only for a-priori nonnegative lower bounds.
            require(zero_ok, 'zero bound not available')
            self.skipped += 1
            return ZERO, ZERO
        require(len(packet) in (3, M+2), 'diagonal coordinates')
        beta, intercept, *tail = map(atom, packet)
        if mode == 'ratio':
            require(intercept.lo == 0, 'ratio intercept')
        if len(tail) == 1:
            tail *= M
        if self.maker is None:
            try:
                slack = positive(matrix(a, b, beta, intercept, tail))
            except ValueError as exc:
                raise ValueError(('rejected support', self.index, mode, str(exc))) from exc
            if self.min_slack is None or self.min_slack > slack:
                self.min_slack = slack
            self.verified += 1
        return beta, intercept

    def finish(self):
        require(self.index == len(self.rows), 'unused supports')
        if self.maker is None:
            require(self.index == self.verified+self.skipped, 'support audit')

    def span(self, a):
        high = self.claim(a)[1]
        low = -self.claim(times(a, -1))[1]
        require(0 < low.lo < high.lo, 'positive norm bounds')
        return low, high

    def ratio(self, a, b, floor, sign=1):
        value = self.claim(a if sign == 1 else times(a, -1), b, 'ratio', floor)[0]
        return sign*value

    def affine(self, f, t, center, span, sign=-1):
        """A lower or upper line for F/q on the TWO reciprocal endpoints."""
        a = f if sign == 1 else times(f, -1)
        hint = (sign*center, span, sign)
        beta, intercept = self.claim(a, t.q, 'affine', t.cov.trace, hint, sign == -1)
        ans = [sign*(beta+intercept/q) for q in span]
        if sign == -1:
            require(min(v.lo for v in ans) >= 0, 'nonnegative affine lower bound')
        else:
            # Raising endpoint prices preserves an affine upper bound.
            ans = [I(max(0, v.hi), max(0, v.hi)) for v in ans]
        return ans
