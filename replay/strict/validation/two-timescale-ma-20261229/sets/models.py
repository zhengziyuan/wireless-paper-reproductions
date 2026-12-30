"""Check physical inputs and reversible encodings of finite model parameters."""
from functools import lru_cache
from hashlib import sha256
import numpy as np
from orbits import require,MODES,make_four,from_four


def decode(wire,n,d):
    x=np.frombuffer(bytes.fromhex(wire),dtype='>f8').astype('f8')
    m=n-1
    require(x.shape==(n+2*d+d*d*m*n,) and np.isfinite(x).all(),'native wire size')
    beta=x[:m]
    f=float(x[m])
    a,b=x[n:n+d],x[n+d:n+2*d]
    grid=np.array([[u,v]for u in a for v in b])
    parts=x[n+2*d:].reshape(m*n,d*d).T
    w=parts[:,:m*n//2]+1j*parts[:,m*n//2:]
    return grid,beta,f,w[:,:m],w[:,m:]


def encode(model):
    grid,beta,f,w,z=model
    d=round(len(grid)**.5)
    g=np.column_stack((w,z))
    u=np.r_[beta,float(np.ravel(f)[0]),grid[::d,0],grid[:d,1],g.real.T.ravel(),g.imag.T.ravel()]
    return u.astype('>f8').tobytes().hex()


def operands(raw,n,d):
    if n==6:
        from six import Model
        return Model(raw).exact
    x,b,f,w,z=raw
    parts=np.column_stack((z,w))
    a=x[0:d,1]
    require(np.array_equal(x[::d,0],a),'square axes')
    packed=[a.tolist(),b.tolist(),list(np.broadcast_to(f,(3,))),
            np.stack([parts.real,parts.imag],axis=2).reshape(len(x),12).tolist()]
    return from_four(packed)[1]


def fresh(n,d,g):
    if n==6:
        from six import layout
        return layout(d,g)
    return from_four(make_four(d,g))[0]


def close(a,b):
    for i,(x,y)in enumerate(zip(a,b,strict=True)):
        tolerance=(2.e-13 if i!=1 else 1.e-22)
        require(np.max(abs(x-y))<tolerance,'physical input component '+str(i))


def digest(wire):
    return sha256(bytes.fromhex(wire)).hexdigest()


# Lossless coding only. None of these predictions is used as a phasor
# unless the correction reproduces the original bits.
ONE=1<<96


def mult(x,y):
    a,b=x
    c,d=y
    return ((a*c-b*d)//ONE,(b*c+a*d)//ONE)


def prediction(anchors,d):
    points=np.asarray(anchors,dtype='f8')
    out=np.empty((d*d,len(anchors),2))
    for k,t in enumerate(points):
        origin,first,second=[tuple(int(v*ONE)for v in p)for p in t]
        rev=(origin[0],-origin[1])
        across=mult(rev,first)
        down=mult(rev,second)
        start=origin
        for i in range(d):
            v=start
            for j in range(d):
                out[i*d+j,k,0]=v[0]/ONE
                out[i*d+j,k,1]=v[1]/ONE
                v=mult(v,across)
            start=mult(start,down)
    return out


def compact(model):
    grid,b,f,w,z=model
    d=round(len(grid)**.5)
    q=np.column_stack((w,z))
    values=np.stack((q.real,q.imag),axis=-1)
    anchors=values[[0,1,d]].transpose(1,0,2).tolist()
    ref=prediction(anchors,d)
    offset=(values.view('u8')-ref.view('u8')).view('i8').ravel().tolist()
    # The exact central ray can have zero phase while the predictor
    # rounds to a tiny value of either sign. Preserve large corrections
    # as decimal strings for readers with a binary64 JSON number type.
    offset=[v if abs(v)<2**52 else str(v)for v in offset]
    return [grid[::d,0].tolist(),grid[:d,1].tolist(),b.tolist(),float(np.ravel(f)[0]),anchors,offset]


def recover(p,n,d):
    a,b,beta,f,anchors,offset=p
    m=n-1
    require(len(a)==len(b)==d and len(beta)==m and len(anchors)==m*n//2,'compressed layout')
    values=prediction(anchors,d)
    shift=np.asarray(offset,dtype='i8').reshape(values.shape)
    both=(values.view('u8')+shift.view('u8')).view('f8')
    t=both[:,:,0]+1j*both[:,:,1]
    return np.asarray([[x,y]for x in a for y in b]),np.asarray(beta),f,t[:,:m],t[:,m:]

