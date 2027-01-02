"""Power and derivatives for one realization of ordered surface motion."""
from source import np,need,unique,HERE,key
from schedule import geometry,length,hard,soft
from route import dimensions
from aperture import unpack,read
from communication import Downlink,SNR
from maximin import dual,stationarity,precondition,improve
from curved import solve as refine,hessian


class Visit(Downlink):
    """The physical field is unchanged. A phase step holds the route fixed."""
    def __init__(self,row,reference):
        super().__init__(row['m'],row['n'],row['K'])
        self.code=row['code']
        self.h,self.w=dimensions(self.first,self.second)
        self.dist=geometry(np.empty((self.k,self.h,self.w)))
        self.trip=2*(self.h+self.w-2)
        self.to_snr=SNR/self.scale
        self.mobile=np.angle(np.r_[unpack(row['phi']),unpack(row['theta'])])
        static=reference[key(self.first,[0,0],self.k)]
        self.fixed=np.r_[np.angle(unpack(static)),np.zeros(self.n)]
        self.static_snr=float(row['first'])
        self.free=float(row['free'])
        self.start=row
        self.lock(np.zeros(self.k,int))
        need(len(self.mobile)==len(self.fixed)==self.size and self.trip==row['trip'],
             'reference dimensions')
        need(abs(self.table(self.mobile).max((1,2)).min()*self.to_snr-self.free)<2.e-8
             and np.max(abs(self.table(self.fixed).min(0)*self.to_snr-self.static_snr))<2.e-8,
             'original fields')

    def table(self,x):
        f=self.payout(self.fields(*self.angles(x)))
        return f.reshape(self.k,self.h,self.w)

    def lock(self,path):
        self.path=np.asarray(path,int)
        need(self.path.shape==(self.k,) and self.path.min()>=0 and
             self.path.max()<self.offsets,'one accessible stop per user')
        self.cells=self.idx[self.path]

    def choose(self,x):
        p,t=self.angles(x)
        z=self.A*p
        z[self.target[:,None],self.cells]*=t
        return self.payout(z.sum(1)),self.path

    def smooth(self,x,mu):
        f,J=self.gradient(x,self.path)
        b=f.min()
        w=np.exp((b-f)/mu)
        return float(b-mu*np.log(w.sum())),(w/w.sum())@J

    def batch_routes(self,x,path,mu):
        """Exact phase gradient of a separate soft minimum on each route."""
        p,t=self.angles(x)
        i=np.arange(len(x))[:,None,None]
        j=self.target[None,:,None]
        ix=self.idx[path]
        a=self.A[None,:,:]*p[:,None,:]
        a[i,j,ix]*=t[:,None,:]
        field=a.sum(-1)
        f=self.payout(field)
        low=f.min(-1)
        w=np.exp((low[:,None]-f)/mu)
        c=(-2*self.scale)*field.conj()*w/w.sum(-1,keepdims=True)
        z=(c[:,:,None]*a).imag
        return low,np.column_stack((z.sum(axis=1),z[i,j,ix].sum(axis=1)))


def derivative_test(v,seed=520):
    rng=np.random.default_rng(seed)
    x=rng.uniform(-3.14,3.14,(9,v.size))
    paths=rng.integers(0,v.offsets,(9,v.k))
    low,J=v.batch_routes(x,paths,.15)
    peak=0.
    for i,s in enumerate(x):
        v.lock(paths[i])
        a=v.choose(s)[0]
        fw,D=v.gradient(s,v.path)
        b=v.table(s).reshape(v.k,-1)[v.target,v.path]
        direct=v.payout(v.A@v.full(*v.angles(s)).T)
        peak=max(peak,float(abs(low[i]-min(a))),float(np.max(abs(a-fw))),
                 float(np.max(abs(a-b))),float(np.max(abs(a-direct[v.target,v.path]))),
                 float(np.max(abs(v.smooth(s,.15)[1]-J[i]))))
        need(peak<1.e-10,'fixed geometry')
        dx=rng.standard_normal(v.size)
        dx/=np.linalg.norm(dx)
        w=rng.random(v.k)
        w/=w.sum()
        H=hessian(v,s,v.path,w)
        eps=1.e-5
        results=[]
        for move in (-1,1):
            u=s+move*eps*dx
            value,grad=v.gradient(u,v.path)
            results.append(np.r_[value,w@grad,v.smooth(u,.15)[0]])
        finite=(results[1]-results[0])/(2*eps)
        exact=np.r_[D@dx,H@dx,J[i]@dx]
        need(max(abs(finite-exact))<1.e-7,'gradient, Hessian and smooth derivative')
    return peak


if __name__=='__main__':
    refs=read(HERE/'first.json')
    z=unique()
    for tag in ('8x7-2x4-8','10x10-1x1-32','1x64-1x36-6','8x8-6x6-12'):
        print(tag,derivative_test(Visit(z[tag],refs)))
