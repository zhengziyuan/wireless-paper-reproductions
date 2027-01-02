"""A separate two-receiver test for spatial aliases at fixed power."""
import numpy as np
from itertools import combinations
from pathlib import Path
from scipy.linalg import eigh
from scipy.optimize import brentq
from spacing import HERE,HIGH,P,PITCHES,need,geometry,model,fields,adj
from intervals import Field,table


def spectrum(A,B,t,n):
    I=np.eye(A.shape[0])
    q,v=eigh((A+adj(A))*.5-t*n*I,(B+adj(B))*.5+n*I,subset_by_index=[len(I)-1,len(I)-1])
    return q[0],v[:,0]/np.linalg.norm(v[:,0])


def pairtest(A,B,t,n):
    a,u=spectrum(A,B,t,n)
    b,v=spectrum(B,A,t,n)
    return np.sqrt(max(a,0.)*max(b,0.))-t,u,v


def best(A,B,n):
    """Solve two receivers directly. Total normalized power equals one."""
    def residual(t):
        return pairtest(A,B,t,n)[0]
    high=1.
    while residual(high)>0:high*=2
    t=brentq(residual,0.,high,xtol=1.e-12,rtol=1.e-13)
    gap,u,v=pairtest(A,B,t,n)
    Z=np.stack([u,v],axis=1)
    G=np.array([np.diag(adj(Z)@C@Z).real for C in (A,B)])
    ratio=t*(n+G[0,1])/(G[0,0]-t*n)
    shares=np.array([ratio,1.])/(1.+ratio)
    rates=G.diagonal()*shares/(n+np.array([G[0,1],G[1,0]])*shares[::-1])
    need(abs(gap)<1.e-6 and np.all(shares>0.) and np.max(abs(rates-t))<1.e-6,'achieved pair rates')
    return t


def direction(i,j):
    x=geometry(200)['locations']
    r=np.array(x['pos_user'])[:15]-[0.,0.,550000.]
    s=r[:,:2]/np.linalg.norm(r,axis=1)[:,None]
    return (s[i]-s[j])/.025


def alias_tests():
    screen=[]
    rows=[]
    field=Field()
    for mm in PITCHES:
        C=field(mm)
        H=model(geometry(mm))['nhu_mean']
        H=H/np.linalg.norm(H,axis=1)[:,None]
        overlaps=abs(H@adj(H))**2
        cases=[]
        for i,j in combinations(range(15),2):
            slack,_,_=pairtest(C[i],C[j],HIGH,1./P)
            need(abs(slack)>1.e-7,'pair decision')
            cases.append((slack,i,j))
            screen.append(dict(mm=mm,user1=i+1,user2=j+1,overlap=overlaps[i,j],slack=slack,
                               admissible=int(slack>0.)))
        _,i,j=min(cases)
        w=direction(i,j)*(mm/1000.)
        delta=w-np.rint(w)
        amplitude=np.prod(np.sinc(4.*delta)/np.sinc(delta))
        rows.append(dict(mm=mm,rejected=sum(x[0]<0. for x in cases),user1=i+1,user2=j+1,
                overlap=overlaps[i,j],approx_overlap=amplitude**2,dx=w[0],dy=w[1],
                db=10*np.log10(best(C[i],C[j],1./P)),zero_noise_db=10*np.log10(best(C[i],C[j],0.))))
    # The first sampled, isolated pairwise rejection after admission.
    start=next(j for j,r in enumerate(rows) if not r['rejected'])
    failures=[r for r in rows[start+1:] if r['rejected']]
    need(failures,'test event')
    pick=failures[0];i,j=pick['user1']-1,pick['user2']-1
    d=direction(i,j)
    target=np.rint(d*pick['mm']/1000.)
    need(np.any(target),'spatial alias')
    mm=float(1000.*(target@d)/(d@d))
    C=field(mm)
    peak=dict(predicted_mm=mm,user1=i+1,user2=j+1,dx=mm*d[0]/1000.,dy=mm*d[1]/1000.,
        db=10*np.log10(best(C[i],C[j],1./P)),zero_noise_db=10*np.log10(best(C[i],C[j],0.)))
    return {'pairs':table(screen),'screen':table(rows),'alias':table([peak])}


if __name__=='__main__':
    import argparse
    from pitch_report import same
    c=argparse.ArgumentParser(description=__doc__)
    c.add_argument('--output',type=Path)
    a=c.parse_args()
    if a.output:a.output.mkdir(parents=True)
    for k,data in alias_tests().items():
        name=k+'.csv'
        if a.output:(a.output/name).write_bytes(data.encode('utf8'))
        else:same((HERE/name).read_text('utf8'),data)
        if k!='pairs':print(data)
