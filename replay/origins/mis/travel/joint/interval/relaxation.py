"""A feasible correlation matrix for the stationary semidefinite relaxation.

The proposed integer factors need no accuracy guarantee. Each row has
one private real coordinate and k shared complex coordinates. Dividing
by its exact Euclidean norm defines a feasible row. The resulting Gram
matrix can have rank greater than one and is not a phase command.
"""
from math import isqrt

from static_bound import dy, S, T, gram, number, mid, pattern, decimal, need


def proposal(m,k,prices):
    """Build integer rows using an approximate Woodbury factorization."""
    d = [decimal(x) for x in prices['price']]
    w = [decimal(x) for x in prices['user_weights']]
    _,G = gram(m,k,prices)
    # Lower triangular factor of the midpoint of 100 W^-1 - A D^-1 A^H.
    # All components and pivots below are approximations at scale S.
    left = []
    for i in range(k):
        row = []
        for j in range(i):
            x,y = G[i][j]
            u,v = -mid(x)*S,-mid(y)*S
            low,p = left[j]
            for (a,b),(c,e) in zip(row,low,strict=True):
                u -= a*c+b*e
                v -= b*c-a*e
            row.append((u//p,v//p))
        residual = mid(100/w[i]-G[i][i][0])*S-sum(a*a+b*b for a,b in row)
        need(residual>0,'interior proposal pivot')
        left.append((row,isqrt(residual)))
    for col,weight in zip(zip(*pattern(m,k),strict=True),d,strict=True):
        vec = []
        for z,(row,p) in zip(col,left,strict=True):
            u,v = (mid(val/weight)*S for val in z)
            for (a,b),(c,e) in zip(row,vec,strict=True):
                u -= a*c-b*e
                v -= a*e+b*c
            vec.append((u//p,v//p))
        yield mid((1/weight).root()),[(a,-b) for a,b in vec]


def score(A,rows):
    """Lower bound from any nonzero integer rows, regardless of proposal."""
    private = dy.ZERO
    shared = []
    for x,values in rows:
        # Normalization uses the actual squared norm as an exact integer.
        n = x*x+sum(a*a+b*b for a,b in values)
        need(n>0,'nonzero factor')
        private += number(x*x,n)
        scale = number(S)/number(n).root()
        shared.append([dy.scale((dy.I(a,a),dy.I(b,b)),scale) for a,b in values])
    cols = [dy.Column(v) for v in zip(*shared,strict=True)]
    need(cols and len(shared)==len(A[0]),'correlation shape')
    profits = []
    for row in A:
        # The private term is sum x^2/n because all manifold entries are
        # unimodular. The shared term is the squared norm of A_i V.
        r = dy.Column(dy.conj(z) for z in row)
        value = private+sum(dy.energy(r.inner(q)) for q in cols)
        profits.append(value.lo)
    return max(0,min(profits)*(T//100)//S)


def bracket(m,k,prices,lower,upper):
    feasible = score(pattern(m,k),proposal(m,k,prices))
    # A rank-one phase command is also feasible for the relaxation.
    lo = max(lower,feasible)
    hi = min(upper,(m[0]*m[1])**2*(T//100))
    need(0<lo<=hi,'semidefinite bracket')
    # Ceiling on (available upper - relaxed optimum) / relaxed optimum.
    parts = ((hi-lo)*10**9+lo-1)//lo
    return lo,hi,parts
