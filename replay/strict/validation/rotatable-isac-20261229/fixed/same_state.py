"""Cross-language verification at the two independently chosen endpoints."""
from checks import *
from banks import raw
from fixed_ao import pack


def probe(w):
    j,k=np.indices(w.shape)
    z=np.exp(1j*(j+1)*(k+1)*.79)*np.sqrt(1+j+k)
    return z/np.linalg.norm(z)


def controls(a,b,w,g,rho=10.):
    # Eliminate the optimal amplitude, with positive pattern overlap.
    D=probe(w)
    def val(x):
        q=abs(adj(a)@x)**2
        s=np.diag(q).copy()
        np.fill_diagonal(q,0.)
        r=np.log1p(s/(q.sum(axis=1)+.001)).sum()/np.log(2.)
        p=(abs(adj(b)@x)**2).sum(axis=1)
        return r-rho+(rho/2.)*(p@g)**2/(p@p)
    d=1e-5/max(1.,np.linalg.norm(a))
    dif=[]
    for h in (d,d*.5):
        dif.append((val(w+h*D)-val(w-h*D))/(2.*h))
    # Differentiate through the optimum using a fixed-amplitude partial.
    y=adj(a)@w
    z=adj(b)@w
    power=(abs(y)**2).sum(axis=1)+.001
    other=y.copy();np.fill_diagonal(other,0.)
    j=(abs(other)**2).sum(axis=1)+.001
    grad=2./np.log(2.)*a@(y/power[:,None]-other/j[:,None])
    p=(abs(z)**2).sum(axis=1)
    amp=p@p/(p@g)
    grad-=(2.*rho)/amp**2*b@((p-amp*g)[:,None]*z)
    raw=float(np.vdot(grad,D).real)
    difference=(4.*dif[1]-dif[0])/3.
    need(np.isfinite(difference)and np.isfinite(grad).all(),'gradient')
    return grad,[raw,float(difference),float(abs(raw-difference)/max(1.,abs(raw)))]


def audit(row,rho=10.):
    i=row['index']
    h,s,t,p=inputs(i)
    dims,k,b,p0=scenario(i//100)
    v=raw(k,dims,i%100)
    need(p==p0,'link power')
    exchange=dict(index=i,directions=v['bu'],gains=v['bu_gain'],H=h,shape=dims,b=b,power=p)
    stats=[]
    for side,name in enumerate(NAMES):
        item=row[name]
        power=physical((h,s,t,p),item,rho)
        old=row['checks'][side]
        for key in ('power','tangent','complementarity'):
            need(abs(power[key]-old[key])<1e-7*max(1.,abs(old[key])),'terminal diagnostics')
        w=decode(item)
        g,z=controls(h,s,w,t,rho)
        exchange[name]=w
        exchange[name+'_gradient']=g
        exchange[name+'_fields']=[item['rate'],item['nmse'],item['iota'],item['utility'],*item['sinr']]
        stats.append(z)
    return exchange,stats


def records(section):
    need(0<=section<4,'section')
    for i in range(section*500,section*500+500,10):
        for row in read(HERE/'endpoints'/f'values-{i:04d}.json'):
            yield row


def summary(entries):
    stats=np.array(entries)
    need(stats.shape==(500,2,3) and np.isfinite(stats).all(),'gradient check count')
    return [dict(max_scaled=float(v[:,2].max()),above=int((v[:,2]>1e-6).sum()),
                          worst=int(v[:,2].argmax()),values=v[int(v[:,2].argmax())].tolist())
             for v in stats.transpose(1,0,2)]


def prepare(section,records_for_section,file=None):
    packet=[];entries=[]
    for i,row in enumerate(records_for_section):
        need(row['index']==section*500+i,'channel index')
        x,stat=audit(row)
        if file is not None:packet.append(x)
        entries.append(stat)
    if file is not None:pack(packet,file)
    return summary(entries)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('section',type=int,choices=range(4))
    parser.add_argument('--mat',type=Path,help='new destination for MATLAB checks')
    args=parser.parse_args()
    print(prepare(args.section,records(args.section),args.mat))
