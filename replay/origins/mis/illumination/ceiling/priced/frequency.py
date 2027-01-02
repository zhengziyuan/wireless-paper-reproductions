"""Fast rejection of sixth-root output angles by a checked integer Fourier sum."""
from functools import lru_cache
from math import isqrt
import numpy as np
from echo_cells import need
from exact_geometry import D
from loop_screen import gather
from priced_screen import nearest
from star_grid import blocks

K = 6
ORDER = 6
P = 2**11
R = 2**28
ROOT = isqrt(3*R*R)


@lru_cache(None)
def grid():
    p,q,order,starts = gather(K)
    levels = 5**p - 5**q
    codes = np.r_[levels,(levels[:,None]-levels[None]).ravel()][order[starts]]
    mid = len(codes)//2
    need(len(codes)==2*mid+1 and np.all(codes==-codes[::-1]), "harmonic pairing")
    digits = []
    for code in codes[mid+1:]:
        track = []
        for _ in range(K):
            d=(code+2)%5-2
            code=(code-d)//5
            track.append(d)
        need(code==0 and sum(track)==0, "balanced powers")
        digits.append(track)
    angles = next(blocks(K,ORDER,ORDER**(K-1)))
    need(len(angles)==7776 and np.all(angles[:,0]==0), "fixed reference root")
    freq = (np.asarray(digits) @ angles.T)%ORDER
    # 2 cos and -2 sin/sqrt(3) at each sixth root.
    real = np.array([2,1,-1,-2,-1,1], np.int32)
    imag = np.array([0,-1,-1,0,1,1], np.int32)
    return angles, np.vstack((real[freq],imag[freq]))


def prune(base, xr, xi, target):
    """Mark all angles that may exceed target/D. Zero means safely discarded."""
    _,table = grid()
    n = xr.shape[1]//2
    need(xr.shape==xi.shape and table.shape==(2*n,7776), "coefficient list")
    need(max(np.max(abs(xr)),np.max(abs(xi)))<=1024*D*D, "harmonic range")
    x = xr[:,n+1:]+xr[:,:n][:,::-1]
    y = xi[:,n+1:]-xi[:,:n][:,::-1]
    # a/P approximates x/D^2 to 1/(2P). b/P approximates sqrt(3)y/D^2
    # to at most 1/(2P) + 1/D + 2048/R < 1/P.
    a = nearest(x, D*D//P)
    b = nearest(nearest(y,D)*ROOT, D*R//P)
    need(np.max((2*abs(a)+abs(b)).sum(axis=1))<2**31, "integer Fourier sum")
    weights = np.column_stack((a,b)).astype(np.int32)
    score = np.einsum("if,fj->ij",weights,table,dtype=np.int32,optimize=False)
    remainder = (base+2*int(target))*D-xr[:,n]
    cutoff = remainder//(D*D//(2*P))-2*n
    return score > cutoff[:,None]
