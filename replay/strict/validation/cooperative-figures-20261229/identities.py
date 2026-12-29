"""Exact finite moment checks for four scalar limits of the JSAC formulas."""
from fractions import Fraction as F
from itertools import product

# Proper, mean-zero complex probe with matching mixed moments E z^i (z*)^j
# up to i,j <= 2 for a unit-variance complex Gaussian. This is quadrature,
# not the channel simulator. Integer pairs avoid floating-point arithmetic.
Z = ((0,0),)*4+tuple(product((-1,1),repeat=2))
ONE=(1,0)


def add(a,b):
    return (a[0]+b[0],a[1]+b[1])


def mul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def power(a):
    return a[0]**2+a[1]**2


def mean(values):
    xs=list(values)
    return F(sum(xs),len(xs))


def physical():
    e12=mean(power(add((2,0),mul((3,0),z))) for z in Z)
    p=F(3,4)
    mean_gain=power(ONE)
    projected=mean(power(mul(add(ONE,z),ONE)) for z in Z)
    e11=[]
    for phase in (1,-1):
        e11.append(mean(power(add(add(ONE,d),mul((phase,0),mul(add(ONE,r),add(ONE,g)))))
                        for d,r,g in product(Z,repeat=3)))
    e45=mean(power(add(ONE,z))**2 for z in Z)
    return {'12':(e12,2+3),'30d':(p*mean_gain,p*projected),
            '11c':(tuple(e11),(6,6)),'45c':(e45,1+2+2)}


def verify():
    for i,j in product(range(3),repeat=2):
        def monomial(z):
            v=ONE
            for _ in range(i):
                v=mul(v,z)
            for _ in range(j):
                v=mul(v,(z[0],-z[1]))
            return v
        got=tuple(mean(monomial(z)[k] for z in Z) for k in range(2))
        if got!=(((1,1,2)[i] if i==j else 0),0):
            raise ValueError('quadrature failed')
    values=physical()
    expected={'12':(13,5),'30d':(F(3,4),F(3,2)),'11c':((8,4),(6,6)),'45c':(7,5)}
    if values!=expected:
        raise ValueError('scalar counterexample changed')
    return values


if __name__=='__main__':
    for k,(a,b) in verify().items():
        print(k,'from signal model',a,'printed limit',b)
