"""Additional supports from the two projected energies under each phase rule."""
from cooperation import *


def refine(s,rho,old):
    u=len(s['D'])
    P=np.full((u,u),1./u)
    Q=np.eye(u)-P
    basis=[]
    for T in (P,Q):
        m,q=shape_terms(s,T)
        basis.append((m[None,:],q[None,:]))
    price=np.array(BUDGET)/(POWER+TOL)
    for mode in old:
        scale=rho if mode!='direct' else 0.
        def law1(m,q):
            return [float(x[0])for x in law(m,q,len(s['c']),scale,mode)]
        (a,da),(b,db)=map(lambda x:law1(*x),basis)
        # The chosen slope is deterministic, even for the probability statements.
        for label,c in POLICY.items():
            x=np.maximum(5.,(a+c*da)/price)
            y=np.maximum(5.,(b+c*db)/(max(1,u-1)*price))
            left=(x-1)/(price*x*x)
            right=(y-1)/(price*y*y)
            offset=price*(POWER+TOL)+np.log(x)-2+2/x+(u-1)*(np.log(y)-2+2/y)
            m,q=combine(s,P,Q,left,right)
            mean,sd=law(m,q,len(s['c']),scale,mode)
            limits=(offset+mean+c*sd)/LN2
            j=int(np.argmin(limits))
            if limits[j]<old[mode][label]['bound']:
                old[mode][label]=dict(bound=float(limits[j]),slope=[float(left[j]),float(right[j])],
                   mu=float(price[j]),offset=float(offset[j]),offer=len(BUDGET)*len(ENLARGEMENTS)+j,
                   mean=float(mean[j]),sd=float(sd[j]),supports=[float(x[j]),float(y[j])])
    return old


def calculate(cfg):
    plan=results(cfg)
    for item in plan:
        s=stats(moments(cfg,item['U'],item['db']))
        refine(s,item['elements']/28000,{k:item[k]for k in ('direct','random','free')})
    return plan
