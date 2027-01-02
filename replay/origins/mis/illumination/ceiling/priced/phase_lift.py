"""A degree-two phase lift with a checked matrix remainder."""
from functools import lru_cache
from itertools import combinations_with_replacement
from integer_screen import size, complex_gram
from loop_screen import gather
from exact_geometry import D
from echo_cells import np, need


@lru_cache(None)
def assignments(k):
    p, q, order, starts = gather(k)
    power = 5**p - 5**q
    codes = np.r_[power,(power[:,None]-power[None]).ravel()][order[starts]]
    basis = list(combinations_with_replacement(range(k),2))
    entries = []
    constant = None
    for col, value in enumerate(codes):
        positive, negative = [], []
        for i in range(k):
            digit = (value+2)%5-2
            value = (value-digit)//5
            positive += [i]*int(max(0,digit))
            negative += [i]*int(max(0,-digit))
        need(value==0 and len(positive)==len(negative)<=2,"harmonic code")
        if not positive:
            constant = col
            continue
        # A linear difference is the average of the products obtained by
        # adding the same extra index to the two exponent lists.
        pads = [[i]for i in range(k)] if len(positive)==1 else [[]]
        for pad in pads:
            u = basis.index(tuple(sorted(negative+pad)))
            v = basis.index(tuple(sorted(positive+pad)))
            entries.append((u,v,col,k//len(pads)))
    need(len(set(e[:2] for e in entries))==len(entries) and constant is not None,
         "unique lift entries")
    return len(basis), constant, np.array(entries).T


def factor(matrix):
    # All candidates are checked again using only integer operations.
    m = matrix.shape[-1]
    _,vectors = np.linalg.eigh(matrix)
    v = vectors[...,-5:].copy()
    for _ in range(6):
        for i in range(m):
            z = (matrix[:,i:i+1,:] @ v)[:,0,:]
            v[:,i,:] = z/np.maximum(1.e-14,np.linalg.norm(z,axis=1)[:,None])
    y = np.real(np.sum((matrix@v)*v.conj(),axis=2))
    slack = y[...,None]*np.eye(m)-matrix
    repair = np.maximum(0.,-np.linalg.eigvalsh(slack)[:,0])+1.e-7
    z = np.linalg.cholesky(slack + repair[:,None,None]*np.eye(m))
    need(np.max(abs(z)) < 32, "factor magnitude")
    return np.rint(np.stack([z.real,z.imag],axis=-1)*D).astype(np.int64)


def matrix_support(k,real,imag):
    m, constant, (u,v,ids,mult) = assignments(k)
    need(max(np.max(abs(real)),np.max(abs(imag)))<=1024*D**2,
         "harmonic coefficient range")
    x = np.zeros((len(real),m,m),np.int64)
    y = np.zeros_like(x)
    x[:,u,v] = real[:,ids]*mult
    y[:,u,v] = imag[:,ids]*mult
    a = (x+1j*y)/(k*D**2)
    f = factor(.5*(a+a.conj().swapaxes(1,2)))
    need(f.dtype == np.int64 and np.max(abs(f))<=32*D,"accepted dyadic factor")
    c,d = complex_gram(f,f)
    # Re z* H z <= Re z* (H+F F*) z, with |z_j|=1.
    charge = size(x+k*c, y+k*d).sum(axis=(1,2))
    return -(-real[:,constant]//D) - (-charge//k)
