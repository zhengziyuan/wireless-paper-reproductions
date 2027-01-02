"""Certified tail test for fixed reference angles by a rectangular norm relaxation."""
from integer_screen import complex_gram
from star_grid import roots
from echo_cells import np, need, MASK, WINDOW
from exact_geometry import D


def operators(raw, stops, b):
    """Raw integer coefficients per (target, reference, cell, component)."""
    k = len(stops)
    n = len(b)
    w = np.zeros((n, 100, 65, 2), np.int64)
    for i, s in enumerate(stops):
        w[:, MASK[s], 0] += raw[i][b[:, i]][:, MASK[s]]
        w[:, WINDOW[s], 1+np.arange(64)] = raw[i][b[:, i]][:, WINDOW[s]]
    return w


def proposals(raw, steps=40, rank=6):
    """Only the integer witness is checked. Rank and convergence are immaterial."""
    a = (raw[...,0]+1j*raw[...,1])/D
    t = np.arange(65)[:,None]
    r = np.arange(rank)[None]
    v = np.exp(1j*(t+r+1.)**2*.1234567) / np.sqrt(rank)
    y = a.conj().swapaxes(-1,-2)
    for _ in range(steps):
        w = a@v
        d = np.maximum(.1, np.linalg.norm(w,axis=-1))
        x = y@(w/d[...,None])
        u = np.maximum(1e-6, np.linalg.norm(x,axis=-1))
        v = x/u[...,None]
    h = y@(a/d[...,None])
    m = u[...,None]*np.eye(65)-h
    # A complex Cholesky proposal cancels the nondiagonal entries. The
    # acceptance test below does not use eigenvalue or Cholesky accuracy.
    repair = np.maximum(0.,-np.linalg.eigvalsh(m)[:,0])+1e-7
    f = np.linalg.cholesky(m+repair[:,None,None]*np.eye(65))
    factors = np.rint(np.stack((f.real,f.imag),axis=-1)*D).astype(np.int64)
    return np.rint(d*D).astype(np.int64), factors


def exact_majorant(w, d, factors, k):
    """Upper supports, scaled by D, for exact input within 2/D per summand."""
    need(w.dtype == d.dtype == factors.dtype == np.int64, "signed integers")
    need(-16*D <= np.min(w) and np.max(w) <= 16*D and D//16 <= np.min(d) <=
         np.max(d) <= 256*D and -64*D <= np.min(factors) and np.max(factors) <= 64*D,
         "spectral certificate range")
    # W is (batch,100,65,2). Each row has at most K+1 nonzero columns.
    div = d[:, :, None, None]
    ratio = (2*D*w+div)//(2*div)
    a, b = complex_gram(w.swapaxes(1,2),ratio.swapaxes(1,2))
    c, e = complex_gram(factors,factors)
    # complex_gram forms X @ Y^H. Want W^H diag(1/d) W + F F^H.
    x, y = a+c, e-b
    need(np.max(abs(x))+np.max(abs(y)) < 2**61, "check sum range")
    # Integer residual 1-norm, divided elementwise before summation.
    diag = np.eye(65,dtype=bool)
    real = np.where(diag, x, abs(x))
    total = ((real + abs(y)+D-1)//D).sum(axis=(1,2))
    # At most 1/D per rounded complex ratio. Zero numerators stay zero.
    live = (w!=0).any(axis=-1).sum(axis=-1)
    error = ((abs(w).sum(axis=(2,3))*live).sum(axis=1) + D-1)//D
    return ((d.sum(axis=1)+total+error+1)//2 + 2*100*k)


def upper(raw, stops, b, steps=40, rank=6):
    w = operators(raw, stops, b)
    d, f = proposals(w, steps, rank)
    return exact_majorant(w, d, f, len(stops))
