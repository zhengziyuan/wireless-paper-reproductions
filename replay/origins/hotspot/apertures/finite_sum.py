"""A finite cell sum inside the tilted panels of the Figure 9 reconstruction."""
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
TOP=HERE.parent
sys.path.insert(0,str(TOP))
from channel import need,wave
from transfer import parameters,generate,limits
from instant_solver import operating_point,combine,base_power,downlink,evaluate,residuals
from joint import joint

CASES=('flat','focus','flat-independent','focus-independent')
P=100.
TARGET=10**.3
PITCH=.01


def path_difference(panel,offset,source):
    """Relative distance from each transmitter to the panel cells.

    Rationalize the difference to avoid subtracting two orbital distances.
    The element displacement is always measured from the panel centre.
    """
    vector=panel[None,:]-np.atleast_2d(source)
    squared=np.sum(vector**2,axis=1)[:,None]
    change=2*(vector@offset.T)+np.sum(offset**2,axis=1)[None,:]
    return change/(np.sqrt(squared)+np.sqrt(squared+change))


def elements(level):
    need(level in range(1,8),'panel size')
    a,b=np.mgrid[0:200,0:20*level].reshape(2,-1)
    dx=(a-99.5)*PITCH/np.sqrt(2.)
    dy=(b+.5-10*level)*PITCH
    xyz=np.c_[dx,dy,dx]
    need(len(xyz)==4000*level and max(abs(xyz.mean(axis=0)))<1.e-11,'centred cell coordinates')
    return xyz


def factors(cfg,level,feed_error=False):
    geo=cfg['locations']
    sites=np.array(geo['pos_unit'])
    feeds=np.array(geo['pos_array'])
    focus=np.array([8000.,0.,-5.])
    users=np.array(geo['pos_user'])[-6:]
    need(max(abs(users.mean(axis=0)-focus))<1.e-9,'centre of the service ring')
    offset=elements(level)
    k=2*np.pi/cfg['params']['lambda_c']
    centre=feeds.mean(axis=0)
    flat=np.zeros((6,25),complex)
    fixed=np.zeros_like(flat)
    spread=0.
    for i,x in enumerate(sites):
        inc=path_difference(x,offset,centre)
        out=path_difference(x,offset,users)
        if feed_error:
            val=k*np.max(abs(path_difference(x,offset,feeds)-inc))
            spread=max(spread,float(val))
        to_focus=path_difference(x,offset,focus)
        # With flat drive, no cellwise bias cancels the propagation phase.
        flat[:,i]=np.mean(np.exp(-1j*k*(inc+out)),axis=1)
        # Fixed compensation focuses the incident wave on the ring centre.
        # All six directions and all trials use this same internal bias.
        fixed[:,i]=np.mean(np.exp(-1j*k*(out-to_focus)),axis=1)
    need(max(np.max(abs(t))for t in (flat,fixed))<=1.+1.e-12,'unit voltage bound')
    return dict(flat=flat,focus=fixed),spread


def geometry(level,n=1000,full=False):
    need(operating_point()==(P,TARGET),'physical convention')
    cfg=parameters('9',level)
    need((cfg['M'],cfg['user'],cfg['index'])==(25,6,level),'physical dimensions')
    need(abs(cfg['gain']-.04*level)<1.e-12 and abs(10*np.log10(cfg['beta'])-12.)<1.e-12,
         'aperture and satellite factor')
    data,ids,_=generate(cfg,n)
    need(np.array_equal(ids,np.arange(n)),'every channel')
    m=cfg['gain']*wave(cfg)[1]/np.sqrt(2.)
    a,err=factors(cfg,level,full)
    return data,m,a,err


def adjusted(level,method,data,m,a):
    """Isolate cell coherence in the unit-noise two-hop voltage."""
    need(method in CASES,'case')
    H,G,B,t,price=data
    transfer=a[method.split('-')[0]]
    sigma=1./np.sqrt(4000*level) if method.endswith('-independent')else 1.
    # Preserve the per-panel complex Gaussian innovations in both controls.
    # Independent cell noise has variance 1/N after voltage averaging.
    return H,G,m*transfer+sigma*(B-m),t,price


def representation(level,method,n=1000,prepared=None):
    data,m,a,err=geometry(level,n,True)if prepared is None else prepared
    H,G,B,t,p=adjusted(level,method,data,m,a)
    sol=joint(H,G,B,t,p,600)
    return sol


def solve(level,method,n=1000):
    with limits(P,TARGET):
        return representation(level,method,n)
