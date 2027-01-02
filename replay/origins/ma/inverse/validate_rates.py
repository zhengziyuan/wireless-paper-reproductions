"""Check the projector identity and the logarithmic-rate quadrature."""
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
from projector import evaluate,attenuation
from rician import operator,require


def integrated(n,S,order):
    """Integrate the conditional Laplace transform to get an inverse mean."""
    m=len(S)
    target=[]
    z,w=roots_legendre(order)
    for i in range(m):
        scale=1.+S[i,i].real
        upper=np.log1p(scale)
        t=upper*(z+1.)*.5
        tau=np.expm1(t)/scale
        f=attenuation(n,S,i,tau)
        target.append(upper*.5*(w@(f*(1.-tau)**(n-m-1)*np.exp(t)))/scale)
    return np.array(target)


def check_rates():
    z=np.linspace(0.,1.,19)
    central=[]
    for n,m in [(2,2),(4,1),(6,5),(8,3)]:
        S=np.zeros((m,m),complex)
        b=np.geomspace(.03,50.,m)
        expected=[quad(lambda t:np.exp(-t)*(1-(1+c*t)**(-(n-m+1)))/t,
                       0.,np.inf,epsabs=1.e-12,epsrel=1.e-12)[0]/np.log(2.) for c in b]
        y=evaluate(n,S,b,80)
        central.append(np.max(abs(y-expected)))
    ray=attenuation(4,np.array([[30.]]),0,z)
    direct=np.max(abs(ray-np.exp(-30*z)))
    rng=np.random.default_rng(86427)
    special=[]
    # Only the target's direct path is nonzero.
    from scipy.special import hyp1f1
    special.extend(abs(attenuation(6,np.diag([2.,0.,0.,0.]),0,z)-hyp1f1(3.,6.,-2.*z)))
    special.extend(abs(attenuation(6,np.diag([0.,31.,12.,44.]),0,z)-1.))
    for b in (.01,3.,12.):
        v=attenuation(5,np.diag([2.*b,b]),0,z)
        special.extend(abs(v[j]-np.exp(-b)*quad(
            lambda t:t**3*(4.+b*t)*np.exp(-(2.*u-1.)*b*t),0.,1.)[0]) for j,u in enumerate(z))
    for bad in (np.array([[1.,2.],[0.,1.]]),np.diag([-1.,1.])):
        try:
            attenuation(4,bad,0,[0.])
        except ValueError:
            continue
        raise ValueError('invalid matrix accepted')
    inverse=[]
    rates=[]
    for n,m,level in ((4,3,1.),(6,5,0.),(6,5,.10),(6,5,6.),(6,5,100.),(8,4,6.),(8,7,2.)):
        t=rng.normal(size=(n,2))
        u=rng.uniform(-.6,.6,(m,2))
        if level==6:
            u[0]=u[1]
        C=np.sqrt(level)*np.exp(2j*np.pi*(t@u.T))
        S=C.conj().T@C
        b=np.geomspace(.09,24.,m)/(1.+level)
        left=np.diag(operator(n,S)[0]).real
        right=integrated(n,S,72)
        inverse.extend(abs(left-right)/left)
        score1=evaluate(n,S,b,48)
        score2=evaluate(n,S,b,72)
        rates.extend(abs(score1-score2))
        require(np.all(score2+1.e-9>=np.log2(1.+b/left)),'Jensen order')
    ans=dict(central=float(max(central)),single=float(direct),special=float(max(special)),
             inverse_cross_relative=float(max(inverse)),quadrature_change=float(max(rates)),
             models=7,users=len(rates))
    require(max(central)<1.e-9 and direct<1.e-11 and max(special)<1.e-10 and max(inverse)<2.e-8 and max(rates)<2.e-6,
            str(ans))
    return ans


if __name__=='__main__':
    print(check_rates())
