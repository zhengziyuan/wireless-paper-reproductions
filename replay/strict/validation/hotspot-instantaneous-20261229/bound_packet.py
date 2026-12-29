"""Create a MATLAB exchange without retaining simulator-specific objects."""
import numpy as np
from instant import need
from scipy.io import savemat
from phase_ceiling import blocks
from ceiling import protect


def reduced(cfg,starts,report,start):
    field,other=blocks(cfg,starts)
    _,_,_,price=protect(other)
    T=field[start:start+500]
    G=T[:,:,1:,:].transpose(0,2,1,3)
    # Each 6 by 16 reflected block has one transmit row up to a user scalar.
    j=np.argmax((abs(G)**2).sum(axis=-1),axis=-1)
    basis=G[np.arange(len(G))[:,None],np.arange(25)[None,:],j,:]
    den=(abs(basis)**2).sum(axis=-1)
    mult=(G*basis[:,:,None,:].conj()).sum(axis=-1)/den[:,:,None]
    err=float(np.max(abs(G-mult[:,:,:,None]*basis[:,:,None,:])))
    need(err<1.e-13 and len(T)==500,'factorization')
    z=dict(d=T[:,:,0,:],base=basis,mult=mult,g=other[start:start+500],price=price[start:start+500],
           sizes=report['sizes'],choice=report['choices'][start:start+500],ref=report['limits'][start:start+500])
    return z,err


def exchange(file,z):
    with file.open('xb')as fp:
        savemat(fp,z)
