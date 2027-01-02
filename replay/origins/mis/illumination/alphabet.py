"""Finite-alphabet search using necessary received-field inequalities.

A fixed complex dual price gives a lower bound on the residual field
magnitude of every word with at least the incumbent SINR. Cover its phase
by a single alphabet sector. The loss of real projection is separable.
Branches that exceed the loss budget in one sector need not be enumerated
there. Sector overlap can duplicate, but never remove, a feasible word.
"""
from signed_paths import np,math,need,unpack,score

PAD=2.e-8


def cutoff(p,w,value):
    # p*(abs((a-wB)u)**(4/3) + sum(abs(w)**(4/3))*p**(-1/3))**3 >= value
    return max(0.,(value/p)**(1./3.)-sum(abs(w)**(4/3))*p**(-1./3.))**.75


def alphabet(bits):
    return np.array([1.,-1.],complex)if bits==1 else np.array([1.,1j,-1.,-1j])


def restrictions(C,bits,t,n):
    roots=alphabet(bits)
    h=2.*np.pi/len(roots)
    centers=(np.arange(n)+.5)*(h/n)
    axes=np.exp(-1j*centers)
    proj=np.real(axes[:,None,None]*(C[:,None]*roots))
    order=np.argsort(-proj,axis=2,kind='stable')
    losses=np.take_along_axis(-proj,order,axis=2)
    peak=-losses[:,:,0].sum(1)
    losses-=losses[:,:,:1].copy()
    cap=peak-t*math.cos(h/(2*n))+PAD
    for j in np.flatnonzero(cap>=0.):
        ids=np.flatnonzero(losses[j,:,1]<=cap[j])
        yield int(j),float(cap[j]),ids,losses[j,ids],order[j]


def estimate(A,p,v,bins=96,limit=300000):
    b=v['bits']
    w=unpack(v['weights'])
    C=A[0]-w@A[1:]
    threshold=cutoff(p,w,v['sinr'])
    count=0
    sectors=0
    active=0
    for j,cap,ids,cost,perm in restrictions(C,b,threshold,bins):
        sectors+=1
        active=max(active,len(ids))
        rem=np.array([cap])
        for c in cost:
            c=c[c<=cap]
            rem=(rem[:,None]-c).ravel()
            rem=rem[rem>=0.]
            if len(rem)>limit:
                break
        count+=len(rem)
        if count>limit:break
    return dict(words=int(count),active=active,nonempty=sectors,
                overflow=count>limit,bins=bins,cut=threshold)


def lists(remaining,charge,limit):
    """List all assignments in a separable loss budget, or flag excess."""
    digits=np.empty((1,0),np.int8)
    rem=np.array([remaining])
    if limit<1:
        return None
    # Expensive replacements first to keep the early tables small.
    seq=np.argsort(-charge[:,1],kind='stable')
    for index in seq:
        prev,r=np.nonzero(rem[:,None]>=charge[index])
        if len(prev)>limit:
            return None
        rem=rem[prev]-charge[index,r]
        digits=np.column_stack((digits[prev],r.astype(np.int8)))
    return digits[:,np.argsort(seq)]


def best_word(A,p,roots,ids,order,digits):
    """Evaluate in batches to bound memory even for near ties."""
    record=-math.inf,None
    base=roots[order[:,0]]
    for i in range(0,len(digits),2048):
        word=digits[i:i+2048]
        values=np.broadcast_to(base,(len(word),len(base))).copy()
        values[:,ids]=roots[order[ids[None,:],word]]
        r=score(values@A.T,p)
        k=int(np.argmax(r))
        if r[k]>record[0]:
            record=float(r[k]),values[k].copy()
    need(record[1]is not None and abs(float(score(A@record[1],p))-record[0])<1.e-9,
         'direct word evaluation')
    return record


def encode(u,bits):
    z=alphabet(bits)
    idx=np.argmin(abs(u[:,None]-z[None,:]),axis=1)
    need(max(abs(z[idx]-u))<1.e-9,'alphabet recovery')
    return idx.tolist()


def count_changes(first,second,bits):
    return int(min(np.sum(abs(first-r*second)>1.e-9) for r in alphabet(bits)))


def enumerate_arms(A,p,bits,start,weights,*,bins=96,limit=300000):
    """Exhaust surviving sectors for one fixed price, or mark any excess."""
    word=alphabet(bits)[encode(start,bits)]
    baseline=best=float(score(A@word,p))
    threshold=cutoff(p,weights,baseline)
    residual=A[0]-weights@A[1:]
    omitted=[]
    tested=regions=0
    high=0.
    cosine=math.cos(math.pi/(bins*(1<<bits)))
    # Keep the threshold fixed, so sector counts can be rechecked.
    for j,cap,ids,cost,order in restrictions(residual,bits,threshold,bins):
        regions+=1
        digits=lists(cap,cost,limit-tested)
        if digits is None:
            omitted.append(j)
            upper=(cap+threshold*cosine)/cosine
            high=max(high,p*(upper**(4/3)+p**(-1/3)*sum(abs(weights)**(4/3)))**3)
            continue
        value,u=best_word(A,p,alphabet(bits),ids,order,digits)
        if value>best:
            word=u
            best=value
        tested+=len(digits)
    need(tested>0 or omitted,'an incumbent sector must survive')
    return dict(word=encode(word,bits),initial=baseline,value=best,
                upper=max(best,high)+2.e-10*(1.+best),bins=bins,
                sectors=regions,unresolved=omitted,trials=tested,
                changes=count_changes(word,start,bits))


def exhaustive_tests(seed=2901):
    from itertools import product
    rng=np.random.default_rng(seed)
    n=0
    for bits in (1,2):
        roots=alphabet(bits)
        for k,m in [(1,5),(3,6),(4,7)]:
            # Fix the common phase to enumerate each orbit once.
            family=roots[np.array([(0,*z) for z in product(range(1<<bits),repeat=m-1)])]
            for q in (1.e-4,.003,.5):
                for tied in (True,False):
                    A=np.exp(1j*rng.uniform(0.,6.28,(k,m)))
                    if tied:
                        A[:,1::2]=A[:,0::2][:,:m//2]
                    y=score(family@A.T,q)
                    for w in [np.zeros(k-1,complex),.01*A[1:,0]]:
                        r=enumerate_arms(A,q,bits,family[1],w,bins=15)
                        need(not r['unresolved'] and abs(max(y)-r['value'])<1.e-9,'complete word test')
                        part=enumerate_arms(A,q,bits,family[1],w,bins=15,limit=1)
                        need(part['value']<=max(y)+1.e-9 and part['upper']>=max(y)-1.e-9,'safe cutoff')
                        n+=1
    return n


if __name__=='__main__':
    print(exhaustive_tests(),'comparisons against complete alphabets')
