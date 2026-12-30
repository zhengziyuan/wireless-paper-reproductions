"""Optional local build of the serial dual search, with no external dependencies."""
import ctypes
from pathlib import Path
import numpy as np


def compiled(path):
    lib=ctypes.CDLL(str(Path(path).resolve(strict=True)))
    fn=lib.dual
    fn.argtypes=[ctypes.c_int,ctypes.c_int]+[ctypes.c_void_p]*5
    fn.restype=ctypes.c_int
    def search(lam,energy,power):
        n,m=lam.shape
        if energy.shape!=(n,m)or power.shape!=(n,):raise ValueError('dual dimensions')
        d,p,q=[np.ascontiguousarray(x,dtype=np.float64)for x in (lam,energy,power)]
        nu=np.empty(n,np.float64)
        steps=np.empty(n,np.int64)
        ok=fn(n,m,*(x.ctypes.data for x in (d,p,q,nu,steps)))
        if ok!=1:raise ValueError('bisection input or arithmetic')
        return nu,steps
    return search
