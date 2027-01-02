"""Shared sliding-surface geometry in explicit row and column coordinates."""
from pathlib import Path
import json
import numpy as np

HERE=Path(__file__).resolve().parent
STRICT=HERE.parents[1]/'strict/validation'
COMM=STRICT/'mis-communications-20261229'
SENSE=STRICT/'mis-sensing-closed-20261229'


def read(p):
    return json.loads(p.read_bytes())


def need(condition,label):
    if not condition:raise ValueError(label)


def squared(z):return z.real*z.real+z.imag*z.imag


def pack(z):return np.stack((z.real,z.imag),axis=-1).tolist()


def unpack(q):
    v=np.array(q).reshape(-1,2)
    return v[:,0]+1j*v[:,1]


def rays(az,polar):
    az=np.radians(az);polar=np.radians(polar)
    return np.column_stack([np.cos(az)*np.sin(polar),np.sin(az)*np.sin(polar)])


def steering(first,direction,pitch,columns):
    r,c=np.indices(first).reshape(2,-1)
    coords=np.stack([c,r]) if columns else np.stack([r,c])
    return np.exp((2j*np.pi*pitch)*(direction@coords))


def shifts(first,second):
    r,c=first;h,w=second
    need(0<r and 0<c and 0<=h<=r and 0<=w<=c,'apertures')
    if h*w==0:return np.empty((1,0),int)
    row,col=np.indices((r-h+1,c-w+1)).reshape(2,-1)
    i,j=np.indices((h,w)).reshape(2,-1)
    return (row*c+col)[:,None]+(i*c+j)


class Array:
    def __init__(self,first,second,A):
        self.first=list(first)
        self.second=list(second)
        self.idx=shifts(first,second)
        self.A=np.ascontiguousarray(A,dtype=complex)
        self.k,self.m=A.shape
        self.offsets,self.n=self.idx.shape
        self.target=np.arange(self.k)
        need(self.m==np.prod(first),'steering length')
        if self.n:
            self.unit=A[:,self.idx[0]].T.copy()
            self.offset=A[:,self.idx[:,0]].T.copy()
            need(np.max(abs(A[:,self.idx].transpose(1,2,0)-self.offset[:,None,:]*self.unit))<1.e-12,
                 'origin and steering shift')
        self.size=self.m+self.n

    def fields(self,phi,theta):
        # First compute the unshifted coherent sum. The overlapped cells
        # contribute a correction with a common steering ramp per position.
        y=(phi@self.A.T)[...,None,:]
        if self.n:
            v=phi[...,self.idx]*(theta[...,None,:]-1.)
            z=(v.reshape(-1,self.n)@self.unit).reshape(v.shape[:-1]+(self.k,))
            y=y+self.offset*z
        return y.swapaxes(-2,-1)

    def full(self,phi,theta):
        W=np.tile(phi,(self.offsets,1))
        if self.n:W[np.arange(self.offsets)[:,None],self.idx]*=theta
        return W

    def angles(self,x):
        z=np.exp(1j*x)
        return z[...,:self.m],z[...,self.m:]

    def response(self,phi,theta):
        fields=self.fields(phi,theta)
        need(max(abs(abs(phi)-1.))<1.e-12 and
             np.all(abs(abs(theta)-1.)<1.e-12),'unit magnitude')
        direct=self.A@self.full(phi,theta).T
        need(np.max(abs(direct-fields))<1.e-9,'field check')
        return direct

    def choose(self,x):
        scores=self.payout(self.fields(*self.angles(x)))
        take=np.argmax(scores,axis=-1)
        return np.max(scores,axis=-1),take

    def smooth(self,x,mu):
        # Evaluate a stable soft minimum at a best position for each user.
        z,a=self.choose(x)
        f,J=self.gradient(x,a)
        need(np.max(abs(f-z))<1.e-8,'binary score')
        low=f.min()
        weights=np.exp((low-f)/mu)
        mass=weights.sum()
        return float(low-mu*np.log(mass)),(weights/mass)@J

    def finite(self,x,key=41):
        z,idx=self.choose(x);value,J=self.gradient(x,idx)
        rng=np.random.default_rng(key)
        err=0.
        for _ in range(3):
            d=rng.normal(size=self.size)
            d/=np.linalg.norm(d)
            step=1.e-5
            a,b=[self.gradient(x+t*d,idx)[0]for t in (-step,step)]
            err=max(err,float(np.max(abs((b-a)/(2*step)-J@d)/np.maximum(1.,abs(J@d)))))
        need(err<1.e-5 and max(abs(z-value))<1.e-8,'angular Jacobian')
        return err
