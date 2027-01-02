"""Adaptive field prices for sectors of the desired response, not the residual.

Each price is a proposal. Recompute its actual linear support over
the full phase alphabet before ruling out any word. If the finite
enumeration limit is reached, keep an upper bound on that sector.
"""
from signed_paths import (np,math,need,unpack,pack,local,score,controls,
                          read,dump,HERE,SENSE,Path)
from alphabet import (PAD,alphabet,cutoff,encode,lists,best_word,enumerate_arms,
                      count_changes)
from scipy.optimize import minimize


def projection(A,roots,w):
    c=A[0]-w@A[1:]
    x=(c[:,None]*roots).real
    idx=np.argsort(-x,axis=1,kind='stable')
    cost=-np.take_along_axis(x,idx,axis=1)
    support=-cost[:,0].sum()
    return float(support),cost-cost[:,:1],idx


def sector_high(p,w,maximum,cosine):
    gain=(max(maximum,0.)+PAD)**(4/3)+p**(-1/3)*sum(abs(w)**(4/3))
    return p*gain**3/cosine**4


def fit_price(A,p,roots,w0,cosine,incumbent,rounds=24):
    """Solve a small convex outer approximation. Check the actual support."""
    k=len(w0)
    scale=A.shape[1]
    record=None
    Y=[]
    costs=[]
    price=w0
    calls=failures=0
    def cost(z):
        w=z[:k]+1j*z[k:2*k]
        a=np.maximum(1.e-100,abs(w))
        t=max(1.e-12,z[-1])
        g=w*a**(-2/3)*p**(-1/3)/scale**(4/3)
        return (t**(4/3)+(a**(4/3)).sum()*p**(-1/3)/scale**(4/3),
                np.r_[g.real,g.imag,t**(1/3)]*(4/3))
    for step in range(rounds):
        high,loss,order=projection(A,roots,price)
        bound=sector_high(p,price,high,cosine)
        if record is None or bound<record[0]:
            record=bound,price.copy()
        if bound<=incumbent or not k:
            break
        y=A@roots[order[:,0]]
        if Y and min(np.linalg.norm(y-q)for q in Y)<1.e-8:
            break
        Y.append(y)
        costs.append(float(score(y,p)))
        if step+1==rounds:
            break
        matrix=np.array(Y)/scale
        L=np.column_stack((matrix[:,1:].real,-matrix[:,1:].imag,np.ones(len(Y))))
        b=matrix[:,0].real
        z=np.r_[price.real,price.imag,high/scale]
        result=minimize(cost,z,jac=True,method='SLSQP',
            constraints=dict(type='ineq',fun=lambda x:L@x-b,jac=lambda x:L),
            bounds=[(None,None)]*(2*k)+[(1.e-10,None)],
            options=dict(ftol=5.e-12,maxiter=80))
        calls+=1
        failures+=int(not result.success)
        if not np.isfinite(result.x).all():break
        price=result.x[:k]+1j*result.x[k:2*k]
    return record[1],calls,failures,max(costs,default=0.)


def classification(A,p,bits,threshold,price,cosine):
    roots=alphabet(bits)
    peak,cost,order=projection(A,roots,price)
    limit=sector_high(p,price,peak,cosine)
    required=cutoff(p,price,threshold*cosine**4)
    if required<=0.:
        # This price cannot give a useful one-sided separation. In
        # particular, the signed projection may be negative.
        price=price*0.
        peak,cost,order=projection(A,roots,price)
        limit=sector_high(p,price,peak,cosine)
        required=cutoff(p,price,threshold*cosine**4)
    budget=peak-required+PAD
    ids=np.flatnonzero(cost[:,1]<=budget)
    return price,limit,budget,ids,cost[ids],order


def evaluate(A,p,v,u,bins=96,quota=800000,rounds=24):
    # Price and sector are specific to the azimuth of the desired field.
    bits=v['bits']
    h=2.*np.pi/(1<<bits)
    roots=alphabet(bits)
    cosine=math.cos(h/(2*bins))
    initial=best=float(score(A@u,p))
    word=u.copy()
    w0=unpack(v['weights'])
    tried=solves=failed=0
    pending=[]
    details=[]
    unresolved=[]
    for j,angle in enumerate((np.arange(bins)+.5)*h/bins):
        B=A*np.exp(-1j*angle)
        current,top,room,ids,cost,order=classification(B,p,bits,initial,w0,cosine)
        custom=None
        # Cheap sectors can be solved by the original price alone.
        test=lists(room,cost,1024) if room>=0. else None
        if room>=0. and test is None:
            w,count,missed,y=fit_price(B,p,roots,w0,cosine,initial,rounds)
            solves+=count
            failed+=missed
            candidate=classification(B,p,bits,initial,w,cosine)
            if candidate[1]<top:
                current,top,room,ids,cost,order=candidate
                custom=pack(current)
        # Keep the floor fixed across sectors. If a proof does not close,
        # export each sector's price separately.
        if room<0.:
            result='excluded';count=0
        else:
            digits=lists(room,cost,min(180000,quota-tried))
            if digits is None:
                result='bounded';count=0
                unresolved.append(j)
                pending.append(float(top))
            else:
                result='scored';count=len(digits)
                val,cand=best_word(A,p,roots,ids,order,digits)
                if val>best:
                    best=val
                    word=cand.copy()
                tried+=count
        details.append(dict(status=result,tested=count,price=custom))
    need(unresolved or tried>0,'sector coverage')
    return dict(word=encode(word,bits),initial=initial,value=best,
                upper=max([best]+pending)+2.e-10*(1.+best),bins=bins,
                unresolved=unresolved,trials=tried,changes=count_changes(word,u,bits),
                calls=solves,failed=failed,sectors=details)


def advance(A,p,v):
    """Keep each earlier design as a feasible alternative."""
    b=v['bits']
    q=alphabet(b)
    start=unpack(v['phase'])
    before=q[encode(start,b)]
    angle=unpack(v['weights'])
    r=enumerate_arms(A,p,b,before,angle)
    word=q[r['word']]
    limit=min(r['upper'],v['upper'])
    first=float(score(A@before,p))
    second=float(score(A@word,p))
    d=None
    if r['unresolved'] and limit>second*(1.+1.e-8):
        d=evaluate(A,p,v,word)
        word=q[d['word']]
        limit=min(limit,d['upper'])
    value=float(score(A@word,p))
    need(value>=second-1.e-10 and second>=first-1.e-10 and value<=limit+1.e-8,
         'primal and upper')
    return dict(first=first,second=second,sinr=value,upper=max(value,float(limit)),
                word=encode(word,b),changes=count_changes(before,word,b),residual=r,desired=d)


def design(base=None,config=SENSE,start=0,stop=540):
    rows=[]
    pos=0
    for key,A,p,v in controls(base,config):
        if not key[-1]:continue
        if start<=pos<stop:
            rows.append(dict(key=list(key),**advance(A,p,v)))
        pos+=1
    need(pos==540 and len(rows)==stop-start,'quantized records')
    return rows


def blocks(rows,first=0):
    need(first%30==0 and len(rows)%30==0,'thirty records per block')
    for i in range(0,len(rows),30):
        yield 'part-%03d.json'%(first+i),rows[i:i+30]


def load(folder=HERE/'search'):
    return [r for j in range(0,540,30)for r in read(folder/('part-%03d.json'%j))]


def tests(seed=459):
    from itertools import product
    rng=np.random.default_rng(seed)
    count=0
    for b,k,m in [(1,4,9),(2,3,6),(1,1,8)]:
        alphabet0=alphabet(b)
        words=alphabet0[np.array([(0,*t)for t in product(range(1<<b),repeat=m-1)])]
        for power in [1.e-3,.05,.4]:
            for tied in (True,False):
                A=np.exp(1j*rng.uniform(-np.pi,np.pi,(k,m)))
                if tied:A[:,2:4]=A[:,4:6]
                ideal=float(max(score(words@A.T,power)))
                price=3.*rng.normal(size=k-1)+1j*rng.normal(size=k-1)
                item=dict(bits=b,weights=pack(price))
                for cap in (1,150000):
                    result=evaluate(A,power,item,words[1],bins=13,quota=cap,rounds=9)
                    need(result['upper']>=ideal-1.e-8 and result['value']<=ideal+1.e-8,'sector interval')
                    if not result['unresolved'] or cap>1:
                        need(abs(result['value']-ideal)<1.e-8,'resolved projection')
                    count+=1
    return count


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base',type=Path,help='new results of signed_paths.py')
    parser.add_argument('--out',type=Path,help='new directory for optimized phase words')
    args=parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True)
        for f,rows in blocks(design(args.base)):
            dump(args.out/f,rows)
            print(f)
    else:
        print(tests(),'desired-response threshold tests')
