"""Independent scalar channel sums and numerical checks of the revised derivatives."""
import math
import numpy as np
from channels import need, inputs, DIMS, aim, rectangular, WAVE, NOISE
from model import Scene, norm, apply


def fixed(v,i,shape,b,w,t,r,rho,enabled=True,unmasked=False):
    """Explicit world coordinates and stream-by-stream powers, one state at a time."""
    def basis(shape,site,angles):
        x,y,z=angles
        cx,cy,cz=map(math.cos,angles)
        sx,sy,sz=map(math.sin,angles)
        Q=np.array([[1,0,0],[0,cx,-sx],[0,sx,cx]])@np.array(
                   [[cy,0,sy],[0,1,0],[-sy,0,cy]])@np.array([[cz,-sz,0],[sz,cz,0],[0,0,1]])
        coords=np.asarray(site)+rectangular(*shape)@Q.T
        def col(d):
            c=Q[:,2]@d
            if c<=0 and not(b==0 and unmasked):
                return np.zeros(len(coords),complex)
            return np.exp(2j*np.pi/WAVE*(coords@d))*math.sqrt(2*(b+1)*c**b)
        return col
    B=basis(shape,[0.,0.,0.],r[:3])
    S=basis((6,6),[10.,0.,0.],r[3:])
    cross=sum(y*np.outer(B(u),S(z).conj())for u,z,y in zip(v['br'][i],v['rb'][i],v['br_gain'][i]))
    if not enabled:
        cross*=0.
    fields=[]
    k=v['bu'].shape[1]
    for j in range(k):
        d=sum(tap*B(u)for u,tap in zip(v['bu'][i,j],v['bu_gain'][i,j]))
        a=sum(tap*S(u)for u,tap in zip(v['ru'][i,j],v['ru_gain'][i,j]))
        fields.append(d+cross@(t*a))
    targets,pd=aim()
    for u in targets:
        fields.append(B(u)+cross@(t*S(u)))
    c=np.array(fields)
    channel=c.conj()@w
    gamma=[]
    for j,row in enumerate(channel[:k]):
        denom=math.fsum([NOISE]+[abs(a)**2 for n,a in enumerate(row) if n!=j])
        gamma.append(abs(row[j])**2/denom)
    rate=math.fsum(math.log2(1+a)for a in gamma)
    p=np.asarray([sum(abs(row)**2)for row in channel[k:]])
    check=p@pd
    need(check>0.,'positive overlap at independent endpoint')
    scale=(p@p)/check
    nmse=float(np.dot(p-scale*pd,p-scale*pd)/((pd@pd)*scale**2))
    return dict(rate=rate,nmse=nmse,utility=rate-rho*nmse,inv=1./scale,field=c.T,
                pattern=p,sinr=np.array(gamma))


def differential():
    rng=np.random.default_rng(251220987)
    results=[]
    for m,k in DIMS:
        shape=(1,m) if k==3 else (2,m//2)
        v=inputs(m,k,[1,5,10])
        for b,ris in ((0,True),(2,True),(2,False)):
            x=Scene(v,shape,b,.63,10,(90,90 if ris else None))
            w=rng.standard_normal((3,m,k+m))+1j*rng.standard_normal((3,m,k+m))
            w=apply(np.sqrt(.63)/norm(w),w)
            p=np.exp(2j*np.pi*rng.random((3,36)))
            r=rng.uniform(-.1,.1,(3,6))
            if not ris:
                r[:,3:]=0.
            y=x.evaluate(w,p,r)
            peak=0.
            for i in range(3):
                a=fixed(v,i,shape,b,w[i],p[i],r[i],10,enabled=ris)
                peak=max(peak,max(float(np.max(abs(z-y[key][i])/np.maximum(1.,abs(z))))
                                  for key,z in a.items()))
            need(peak<1.e-10,'independent link and field')
            fd=0.
            cache=x.channels(r)
            keys=('gw','angle','rotation')
            for key in keys:
                g=y[key]
                for _ in range(3):
                    d=rng.standard_normal(g.shape)
                    if key=='gw':
                        d=d+1j*rng.standard_normal(g.shape)
                    d=apply(1./norm(d),d)
                    df=(g.conj()*d).real.sum(axis=tuple(range(1,g.ndim)))
                    def val(h):
                        w1=w+h*d if key=='gw'else w
                        p1=p*np.exp(1j*h*d)if key=='angle'else p
                        now=x.channels(r+h*d)if key=='rotation'else cache
                        return x.metrics(w1,x.field(now,p1))['utility']
                    h=2.e-6
                    cd=(val(h)-val(-h))/(2*h)
                    fd=max(fd,float(np.max(abs(df-cd)/np.maximum(1.,abs(df)))))
            need(fd<2.e-6,f'centered derivative error {fd}, {(m,k,b,ris)}')
            results.append(dict(m=m,k=k,b=b,ris=ris,field=peak,derivative=fd))
    return results


if __name__=='__main__':
    a=differential()
    print(len(a),max(z['field'] for z in a),max(z['derivative'] for z in a))
