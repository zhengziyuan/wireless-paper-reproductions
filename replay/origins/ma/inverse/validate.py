"""Small deterministic checks independent of the antenna experiments."""
import numpy as np
from scipy.linalg import expm
from scipy.special import hyp1f1, roots_legendre

from rician import exponential_integrals, spectrum, operator, MeanBound, require


def scalar(d,x):
    return hyp1f1(1,d,-x)/(d-1)


def projection(n,e):
    """Gauss rules for the projection law, up to two other columns."""
    u,w=roots_legendre(96)
    p=(1+u)*.5
    t=1-p
    w=w*.5
    nrow=n-1
    if len(e)==2:
        density=p**(n-2)*(nrow+p*e[1])*np.exp(-t*e[1])
    else:
        b,c=e[1:]
        s=b*p+c*t
        coeff=nrow*(nrow-1)+(nrow-1)*(b+c-t[:,None]*s)+b*c*p[:,None]
        density=(t*p**(n-3))*((coeff*np.exp(-t[:,None]*s))@w)
    require(abs(w@density-1.)<5.e-12,'projection integrates to one')
    return w@(density*scalar(n-len(e)+1,e[0]*p))


def discrepancy(n,d,rng):
    """Derivative in arbitrary Hermitian directions, allowing multiplicities."""
    m=len(d)
    Z=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
    Q=np.linalg.qr(Z)[0]
    S=(Q*d)@Q.conj().T
    A,H=operator(n,S)
    R=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
    W=(R+R.conj().T)/2
    D=Z+Z.conj().T
    D/=np.linalg.norm(D)
    grad=np.vdot(H(W),D).real
    step=1.e-4
    def f(t):
        return np.vdot(W,operator(n,S+t*D)[0]).real
    slope=(8*(f(step)-f(-step))-f(2*step)+f(-2*step))/(12*step)
    return abs(grad-slope)


def checks():
    rng=np.random.default_rng(842053)
    ans={}
    rows=[np.array([0.,.1,.1,1.,20.,20.,63.,0.]),
          np.array([5000.,3500.,1000.,100.,100.,100.,0.,0.]),
          np.array([.001,1.,1.,1.,3.,5.,5.,800.]),np.zeros(8)]
    z=[expm(np.diag(-r)+np.diag(np.ones(7),1))[0,-1]for r in rows]
    ans['simplex_relative']=float(np.max(abs(exponential_integrals(rows)/np.asarray(z)-1)))
    simple=[]
    paired=[]
    tests=[]
    for n,m in ((2,1),(6,5),(8,2),(8,5),(8,7)):
        for level in (0.,.001,2.,25.,888.):
            d=np.zeros(m);d[0]=level
            s,_,_=spectrum(n,d)
            exact=(n-1)/(n-m)*scalar(n,d)
            simple.append(np.max(abs(s-exact)))
    for n in (4,5,8):
        for e in ((1.,.5),(1.,30.),(4.,1.,1.),(10.,.2,3.),(155.,.2,114.)):
            d=np.array(e)
            for j in range(len(e)):
                x=np.roll(d,j)
                paired.append(abs(spectrum(n,x)[0][0]-projection(n,x)))
    for n,e in ((6,[1,1,2,3,5]),(6,[5]*5),(8,[.4,4,6]),(8,[3,3.000000000001,20,150,2000])):
        tests.append(discrepancy(n,e,rng))
    ans.update(principal_axes=float(max(simple)),projected=float(max(paired)),
               pullback=float(max(tests)),rows=len(rows),single_cases=len(simple),
               projected_cases=len(paired),pullback_cases=len(tests))
    errors=[]
    for n,m,k in ((6,5,1.),(6,5,100.),(6,3,.03),(4,3,0.),(4,1,1.)):
        u=rng.uniform(-.7,.7,(m,2))
        t=rng.normal(size=2*n)
        b=rng.uniform(10,150,m)
        fn=MeanBound(n,u,b,k,1.)
        h=2.e-5
        f,G=fn(t)
        for _ in range(3):
            p=rng.normal(size=2*n)
            p/=np.linalg.norm(p)
            q=h*p
            g=(8*(fn(t+q)[0]-fn(t-q)[0])-fn(t+2*q)[0]+fn(t-2*q)[0])/(12*h)
            errors.append(abs(g-p@G))
    ans.update(array_gradient=float(max(errors)),directions=len(errors))
    require(ans['simplex_relative']<1.e-10 and ans['principal_axes']<1.e-12 and
            ans['projected']<1.e-10 and ans['pullback']<1.e-7 and
            ans['array_gradient']<1.e-6,str(ans))
    return ans


if __name__=='__main__':
    print(checks())
