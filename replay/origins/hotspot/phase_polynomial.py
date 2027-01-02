"""Historical two-stage heuristic, expressed in angular coordinates.

The compact polynomial is a diagnostic for the selected archived scripts.
For the conditional moment expansion and a symmetric treatment of all
pairs see optimize.first_stage. The archived objective and the latter
expectation are different functions.
"""
import itertools
import numpy as np
from single_beam import adj,need,physical

GAIN=(1,30,30,10,20,30)
LATER=(1,30,30,10,30,30)
ROWS=(30,30,30,40,50,40)
NEW_ROWS=(30,30,30,40,30,30)


def slots(u):
    # Resolve the assignments actually present in the coefficient builder.
    # The five-user lookup lacks v=6, leaving the previous index in use.
    table=list(itertools.combinations(range(5),2))
    out={}
    for a,b in itertools.combinations(range(u),2):
        if b<5:index=table.index((a,b))
        out[index]=(a,b)
    return out


def pairs(u):
    v=slots(u)
    return [v[i]for i in range(u-1)]


def gram(x):return adj(x)@x


def weight(x,u):
    h,_,_,b,*_=x
    k=16-u
    U=h[:,:k]
    factor=(k*np.eye(16)+b*(U@adj(U)))/(16*(1+b))
    return gram(np.eye(16)-factor)


def form(x,u,chosen=None):
    """Group the real polynomial into homogeneous terms in a unit vector."""
    H,G,R,b,m,m0,c,mg=x
    P=weight(x,u)
    m=m[-u:];h=H[:,-u:].T;r=R[:,-u:].T
    p=mg*m0;q=c/(1+c)
    w=b/(1+b)**2
    D=G[None,:,:]*r[:,None,:]
    C=gram(D)
    Q=(p*b*q/(1+b))*(adj(D)@P@D).sum(axis=0)
    a=b/(1+b)*np.einsum('ui,uij->j',np.sqrt(m*p*q)[:,None]*(h.conj()@P),D)
    f=np.zeros_like(a);A=np.zeros_like(Q);S=np.zeros_like(Q)
    indices=pairs(u)if chosen is None else list(chosen)
    s=[];t=[];M=[];Y=[]
    I=np.eye(16)
    dist=G@adj(G)
    g0=(p/(1+b)/(1+c))**2
    for i,j in indices:
        product=adj(D[i])@D[j]
        mu=np.sqrt(m[i]*m[j])*p*w*q
        cross=(mu*b*np.vdot(h[j],h[i])+g0*16*b*c*c*np.vdot(r[i],r[j]))*product
        A+=cross+adj(cross)
        S+=mu*np.conj(b*np.outer(adj(D[j])@h[i],adj(D[i])@h[j])+
                        (h[i]@h[j])*np.diag(np.conj(r[i]*r[j])))
        A+=g0*b*c*(16*25*b+25*c+25+32)*(C[i]+C[j])
        for z,l in [(i,j),(j,i)]:
            T=I+b*np.outer(h[z],h[z].conj())
            A+=m[z]*p*w*q*(adj(D[l])@T@D[l])
            v=h[l].conj();scale=w*np.sqrt(p*q*m[l])
            f+=m[z]*scale*(v@T@D[l])
            linear=(25.+16./(1.+c))*(v@D[l])+(v@G.conj())*r[l]/(1.+c)
            linear+=b/(1.+c)*(v@dist@D[l])+16.*q*np.vdot(r[z],r[l])*(v@D[z])
            f+=p*scale*linear
            s.append(p*scale*q*b*(v@D[z]))
            t.append(p*scale*q*(v@D[z].conj()))
            M.append(adj(D[z])@D[l])
            Y.append(r[z]*r[l])
    E=np.zeros((u,u))
    for i,j in indices:E[i,j]=E[j,i]=g0*b*b*c*c
    bundle={k:np.array(z).reshape(-1,25)for k,z in [('s',s),('t',t),('Y',Y)]}
    return dict(a=a,Q=Q,f=f,A=.5*(A+adj(A)),S=.5*(S+S.T),C=C,E=E,
                M=np.array(M,dtype=complex).reshape(-1,25,25),**bundle)


class Polynomial:
    """Evaluate the angular derivatives of an inhomogeneous quartic."""
    def __init__(self,terms,alpha):
        self.a=terms['f']-alpha*terms['a']
        self.Q=terms['A']-alpha*terms['Q']
        self.S=terms['S']
        self.M=terms['M']
        self.stack=np.concatenate((self.M,terms['C']),axis=0)
        self.E=terms['E']
        self.s=terms['s'];self.t=terms['t'];self.Y=terms['Y']

    def objective(self,theta):
        x=np.exp(1j*theta)
        c=x.conj();sq=x*x
        T=self.stack@x
        m=len(self.M)
        y=T[:m]@c
        v=(T[m:]@c).real
        beta=self.E@v
        a=self.s@x
        b=self.t@c
        d=self.Y@sq
        Qx=self.Q@x
        Sx=self.S@x
        value=(c@Qx).real+2*(x@(self.a+Sx)+a@y+b@d).real+.5*v@beta
        grad=2*np.imag(c*(Qx+beta@T[m:])-x*(self.a+2*Sx))
        if m:
            dy=(swap(self.M)@c)*x-T[:m]*c
            other=x*(y@self.s)-c*(d@self.t)+2*sq*(b@self.Y)+a@dy
            grad-=2*other.imag
        return float(value),grad

    def check(self,theta):
        z,g=self.objective(theta)
        error=0.
        for d in np.eye(25):
            a,b=[self.objective(theta+s*d)[0]for s in [1.e-5,-1.e-5]]
            error=max(error,abs((a-b)/2.e-5-d@g)/max(np.linalg.norm(g),1.))
        need(error<1.e-6,'phase derivative')
        return error


def swap(x):return np.swapaxes(x,-1,-2)
