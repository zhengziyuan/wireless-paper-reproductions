"""Conservative integer support for price-adjusted nonuniform rows."""
from echo_cells import AXES, INNER, WINDOW, MASK, np, need
from loop_screen import gather, triangles
from integer_screen import size, ceil_root, complex_gram
from exact_geometry import D


def norm(a):
    return ceil_root(a[...,0]**2+a[...,1]**2)


def nearest(a,d):
    return (2*a+d)//(2*d)


def triple_loss(u):
    """Edge coefficients along each triangle are complex, in units 1/D."""
    n = norm(u)
    r = np.maximum(1,n)
    phase = nearest(u*D, r[...,None])
    need(np.max(abs(phase)) <= D, "unit direction")
    a,b = phase[...,0], phase[...,1]
    real = (a[0]*a[1]-b[0]*b[1])*a[2]-(a[0]*b[1]+a[1]*b[0])*b[2]
    error = (1+(D+r-1)//r).sum(axis=0)+8
    c = np.clip(-(-real//D**2)+error,-D,D)
    # If x=1-cos(delta/3), then 1-cos(delta)=x(3-2x)^2.
    # The candidate is used only after the integer inequality below.
    x = np.floor(D*(1-np.cos(np.arccos(c/D)/3))).astype(np.int64)
    x = np.clip(x-1,0,D//2)
    valid = x*(3*D-2*x)**2 <= (D-c)*D**2
    need(valid.all(), "angle inequality")
    return (3*np.maximum(0,n.min(axis=0)-1)*x//D).sum(axis=1)


def parallel_loss(u):
    intensity = norm(u)
    mass = intensity.sum(axis=1)
    total = mass.sum(axis=1)
    m = u.shape[1]
    normed = nearest(u*D,np.maximum(1,mass)[:,None,:,None])
    a,b = complex_gram(u,normed)
    energy = size(a,b).sum(axis=(1,2))+(m*total+D-1)//D
    need(m <= 4 and np.max(total) <= 1000*D and np.max(energy)<=1100*D,
         "parallel edge size")
    return np.maximum(0,np.maximum(0,intensity-1).sum(axis=(1,2))-ceil_root(total*energy))


def cycles(g, stops):
    sites = np.array(AXES)[stops]
    k = len(stops)
    def get(i,j,r):
        return g[:,i*(k-1)+j-int(j>i),r]
    edges, triples, sets, left = triangles(k)
    charges=[]
    for i,j,t in triples:
        u = INNER+sites[i]-sites[j]
        v = INNER+sites[t]-sites[j]
        live=np.all((u>=0)&(u<8)&(v>=0)&(v<8),axis=1)
        x,y,z=WINDOW[stops[i],live],(u[live]+sites[t])@[10,1],WINDOW[stops[t],live]
        charges.append(triple_loss(np.stack((get(i,j,x),get(t,i,y),get(j,t,z)))))
    costs = np.column_stack(charges)
    sums = costs@sets.astype(np.int64).T
    i,j=edges.T
    delta=sites[j]-sites[i]
    for d in np.unique(delta,axis=0):
        ids=np.flatnonzero((delta==d).all(axis=1))
        if len(ids)<2:
            continue
        valid=np.all((INNER-d>=0)&(INNER-d<8),axis=1)
        blocks=left[:,ids]
        for row in np.unique(blocks,axis=0):
            if row.sum()<2:
                continue
            u=np.stack([get(i[t],j[t],WINDOW[stops[i[t]],valid])for t in ids[row]],axis=1)
            sums[:,np.all(blocks==row,axis=1)] += parallel_loss(u)[:,None]
    return np.maximum(costs.sum(axis=1)//(k-2),sums.max(axis=1))


def source(first,stops):
    """first batches follow sorted stops."""
    k = len(stops)
    need(k in (3,4,5,6) and np.max(abs(first))<=8*D, "directional price range")
    a,b=first[...,0],first[...,1]
    p,q,*rest=gather(k)
    off=MASK[stops]
    n=(norm(first)*(~off)).sum(axis=1)
    m=ceil_root(((a*a+b*b)*off).sum(axis=1))
    tangent=n+m
    need(np.min(tangent)>0 and np.max(tangent)<=24*D, "positive row tangent")
    x=a[:,p]*a[:,q]+b[:,p]*b[:,q]
    y=b[:,p]*a[:,q]-a[:,p]*b[:,q]
    g=np.stack((nearest(x,tangent[:,None]), nearest(y,tangent[:,None])),axis=-1)
    need(np.max(abs(g))<=8*D, "directional cross products")
    return g, tangent + (n*n+m*m+tangent-1)//tangent


def bound(first,stops,detail=False):
    from phase_lift import matrix_support
    k=len(stops)
    batch=len(first)
    p,q,order,starts=gather(k)
    off=MASK[stops]
    g, t=source(first,stops)
    loss=cycles(g,stops)
    pair=off[p]&off[q]
    lin=(g*pair[...,None]).sum(axis=2)
    sites=WINDOW[stops[p]]
    live=off[q[:,None],sites]
    mixed=g[:,np.arange(len(p))[:,None],sites]*live[...,None]
    intensity=norm(mixed).sum(axis=1)
    z=(intensity*4+4)//5
    y=nearest(mixed*D,np.maximum(1,z)[:,None,:,None])
    need(np.max(abs(y))<=2*D,"normalised cross product")
    x,b=complex_gram(mixed,y)
    def assemble(l,h):
        v=np.column_stack((l*D,h.reshape(batch,-1)))
        return np.add.reduceat(v[:,order],starts,axis=1)
    xr=assemble(lin[...,0],x)
    xi=assemble(lin[...,1],b)
    coeff=size(xr,xi).sum(axis=1)
    improved=np.minimum(coeff,matrix_support(k,xr,xi))
    ncc=((~off[p])&(~off[q])).sum()//2
    # 2D units: input field rounding, one unit per cross product and
    # two units of loss error per covered-covered edge.
    pad=4*100*k+pair.sum()+2*live.sum()+4*ncc
    pad=pad+((intensity*live.sum(axis=0)).sum(axis=1)+D-1)//D
    base=2*loss-t.sum(axis=1)-z.sum(axis=1)-pad
    limits=np.column_stack((-((base-coeff)//(2*k)), -((base-improved)//(2*k))))
    return (limits,base,xr,xi) if detail else limits
