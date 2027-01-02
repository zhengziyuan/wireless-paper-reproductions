"""Independent per-target RIS designs with a support-function upper bound."""
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from aperture import read,pack,unpack,rays,steering,need,SENSE,squared
from sensing import targets,RECOVERED,DECLARED,PITCH,level

BITS=(1,2,0)
LABELS={1:'RIS 1-bit',2:'RIS 2-bit',0:'RIS continuous'}
PAD=1.e-8


def score(z,factor):
    echo=squared(z)**2*factor
    return echo[...,0]/(1.+echo[...,1:].sum(axis=-1))


def support(c,bits):
    """Exact modulus of a scalar functional on a product of phase alphabets."""
    if bits==0:return np.exp(-1j*np.angle(c))
    step=2.*np.pi/(1<<bits)
    phase=np.angle(c)
    events=np.sort((phase+.5*step)%step)
    interior=.5*(events+np.r_[events[1:],events[0]+step])
    word=np.floor((interior[:,None]-phase[None,:])/step+.5)
    V=np.exp(1j*step*word)
    return V[np.argmax(abs(V@c))]


def weights(z):
    return z[:len(z)//2]+1j*z[len(z)//2:]


def vector(c):
    return np.r_[c.real,c.imag]


def oracle(A,p,bits,w):
    c=A[0]-w@A[1:]
    v=support(c,bits);y=A@v
    s=c@v;alpha=abs(s)
    total=(alpha+PAD)**(4/3)+np.sum(abs(w)**(4/3))*p**(-1/3)
    return float(p*total**3),v,y


def continuous(A,p):
    if len(A)==1:
        return np.zeros(0,complex),support(A[0],0),0
    def fun(z):
        w=weights(z)
        _,v,y=oracle(A,p,0,w)
        scale=abs(y[0]-w@y[1:])
        term=p**(-1/3)
        penalty=np.sum(abs(w)**(4/3))
        g=-scale**(1/3)*y[1:].conj()+term*w/np.maximum(abs(w),1.e-100)**(2/3)
        return scale**(4/3)+term*penalty,(4/3)*vector(g)
    sol=minimize(fun,np.zeros(2*(len(A)-1)),method='BFGS',jac=True,
            options=dict(gtol=1.e-9,maxiter=300))
    w=weights(sol.x)
    v=oracle(A,p,0,w)[1]
    return w,v,int(sol.nit)


def quantized(A,p,bits,control):
    """Separate missed phase words from a convex epigraph problem."""
    k=len(A)-1;h=2.*np.pi/(1<<bits)
    initial=np.exp(1j*h*np.floor(np.angle(control)/h+.5))
    best=float(score(A@initial,p));solution=initial
    limit=math.inf;proof=None
    w=np.zeros(k,complex)
    cuts=[]
    for i in range(1,61):
        b,v,y=oracle(A,p,bits,w)
        value=float(score(y,p))
        if b<limit:limit=b;proof=w.copy()
        if value>best:best=value;solution=v.copy()
        if not k or limit<best*(1+1.e-8):break
        if cuts and min(np.linalg.norm((y-z*z.conj().dot(y)/max(1.e-50,z.conj().dot(z).real)))for z in cuts)<1.e-7:break
        cuts.append(y)
        data=np.array(cuts)
        def objective(z):
            w=weights(z[:-1])
            mag=np.maximum(1.e-100,abs(w))
            f=z[-1]**(4/3)+p**(-1/3)*np.sum(mag**(4/3))
            g=p**(-1/3)*w/mag**(2/3)
            return float(f),(4/3)*np.r_[vector(g),z[-1]**(1/3)]
        def inequality(z):
            return z[-1]-abs(data[:,0]-data[:,1:]@weights(z[:-1]))
        def jac(z):
            c=data[:,0]-data[:,1:]@weights(z[:-1])
            t=(c.conj()/np.maximum(1.e-120,abs(c)))[:,None]*data[:,1:]
            return np.column_stack((t.real,-t.imag,np.ones(len(data))))
        z=np.r_[vector(w),np.max(abs(data[:,0]-data[:,1:]@w))]
        r=minimize(objective,z,method='SLSQP',jac=True,
            constraints=[dict(type='ineq',fun=inequality,jac=jac)],
            bounds=[(None,None)]*(2*k)+[(1.e-8,None)],options=dict(ftol=1.e-10,maxiter=120))
        # A failed epigraph proposal has no special status. Every upper bound
        # is recomputed at the actual complex weights with the exact support.
        if not np.isfinite(r.x).all():break
        w=weights(r.x[:-1])
    return solution,proof,limit,i,float(score(A@initial,p))


def local(A,p,bits,v):
    # Simultaneously test every alphabet replacement of up to two elements.
    a,b=np.triu_indices(len(v),1)
    roots=np.exp(2j*np.pi*np.arange(1,1<<bits)/(1<<bits))
    for step in range(45):
        z=A@v;best=float(score(z,p));pair=None
        inc=(A*v).T
        for r in roots:
            gap=(r-1.)*inc
            t=score(z+gap,p)
            idx=int(np.argmax(t))
            if t[idx]>best+1.e-10:
                best=float(t[idx]);pair=([idx],[r])
            for s in roots:
                test=score(z+gap[a]+(s-1.)*inc[b],p)
                idx=int(np.argmax(test))
                if test[idx]>best+1.e-10:
                    best=float(test[idx]);pair=([a[idx],b[idx]],[r,s])
        if pair is None:return v,step,True
        v[pair[0]]*=pair[1]
    return v,45,False


def response(scene,incidence):
    # The original program adds a positive row ramp. With positive
    # outgoing steering and a transmitter at (-10,0,0), expanding the
    # two leg lengths instead gives -1. Retain +1 as the legacy default.
    # A continuous plate can absorb any of the three ramps.
    need(incidence in (-1,0,1),'path, normal or recorded incidence')
    directions=rays(*targets(scene).T)+np.array([incidence,0.])
    return steering([10,10],directions,PITCH,False)


def solve(scene,ref=RECOVERED,incidence=1):
    A=response(scene,incidence)
    p=level(scene,ref)
    return solve_field(A,p)


def solve_field(A,p):
    """Optimize against an explicit complex field, including nonplanar waves."""
    designs=[]
    for i in range(len(A)):
        R=np.vstack((A[i],np.delete(A,i,axis=0)))
        w,u,steps=continuous(R,p)
        for b in BITS:
            if not b:
                v=u;z=w;trials=steps;rounded=None;swaps=0;stop=None
            else:
                v,z,ub,trials,rounded=quantized(R,p,b,u)
                v,swaps,stop=local(R,p,b,v.copy())
            value=float(score(R@v,p))
            top=oracle(R,p,b,z)[0]
            need(value<=top+1.e-8 and value>0,'bound')
            if b:need(rounded<=value+1.e-8,'rounded control')
            designs.append(dict(target=i,bits=b,sinr=value,upper=top,rounded=rounded,
                 turns=swaps,no_improving_pair=stop,iterations=trials,phase=pack(v),weights=pack(z)))
    return designs

def grid(root=SENSE,incidence=1,ref=RECOVERED):
    x=read(root/'settings.json')
    rows=[]
    for f,j,index in x['lookup']:
        if f not in (15,16):continue
        s=x['points'][index]
        need(s['ms1']==[10,10],'100-element comparator')
        rows.append(dict(figure=f,point=j,index=index,incidence=incidence,values=solve(s,incidence=incidence,ref=ref)))
    need(len(rows)==12,'two panels')
    return rows


def verify(records,root=SENSE,ref=RECOVERED):
    x=read(root/'settings.json')
    results=[]
    for d in records:
        s=x['points'][d['index']]
        A=response(s,d['incidence'])
        p=level(s,ref)
        for bits in BITS:
            designs=[v for v in d['values']if v['bits']==bits]
            need([v['target']for v in designs]==list(range(len(A))),'all targets')
            for j,v in enumerate(designs):
                phi=unpack(v['phase']);z=unpack(v['weights'])
                need(max(abs(abs(phi)-1.))<1.e-11,'modulus')
                if bits:need(max(abs(phi**(1<<bits)-1.))<1.e-10,'finite alphabet')
                y=p*abs(A@phi)**4
                sinr=y[j]/(1.+np.delete(y,j).sum())
                R=np.vstack((A[j],np.delete(A,j,axis=0)))
                high=oracle(R,p,bits,z)[0]
                need(abs(sinr-v['sinr'])<1.e-8 and abs(high-v['upper'])<1.e-8 and sinr<=high+1.e-8,'RIS interval')
            db=lambda key:10.*math.log10(min(a[key]for a in designs))
            results.append(dict(figure=d['figure'],point=d['point'],index=d['index'],bits=bits,label=LABELS[bits],incidence=d['incidence'],
                 best=db('sinr'),upper=db('upper'),rounded=db('rounded')if bits else None))
    return results


def paired(root=SENSE,ref=RECOVERED):
    archive=grid(root,1,ref)
    normal=grid(root,0,ref)
    x=verify(archive,root,ref)
    y=verify(normal,root,ref)
    error=max(abs(a['best']-b['best'])for a,b in zip(x,y,strict=True)if a['bits']==0)
    need(error<1.e-7,'continuous aperture invariance')
    return dict(records=archive,normal=normal,summary=x,normal_summary=y,continuous_gap=error)


if __name__=='__main__':
    for row in paired()['summary']:print(row)
