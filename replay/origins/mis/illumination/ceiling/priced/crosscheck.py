"""Small, deterministic checks against direct fields and exact sixth roots."""
from math import isqrt
import numpy as np
from classes import (K, PROFILE, D, goal, inputs, by_label, representatives,
                     orbits, label, bound, Group, grid, prune, retention)
from echo_cells import WINDOW, need
from loop_screen import gather
from priced_angles import Envelope
from prices import issue, SUGGESTIONS, ETA, debit, required
from exact_geometry import S
from disk_step import finish
from spectral_tail import upper


def cartesian(design):
    data, _ = issue(*design)
    return np.array([[complex(z.lo/S,w.lo/S) for z,w in row] for row in data])


def powers():
    p,q,order,starts=gather(K)
    return p,q,order[starts]


def harmonics(angles):
    # Rebuild the exponents by forming every ordered target pair directly.
    i,j,select=powers()
    pair=angles[:,i]-angles[:,j]
    quadruple=(pair[:,:,None]-pair[:,None,:]).reshape(len(angles),-1)
    terms=np.column_stack((pair,quadruple))
    ids=terms[:,select]%6
    return np.array([2,1,-1,-2,-1,1],np.int64)[ids],np.array([0,-1,-1,0,1,1],np.int64)[ids]


def test_frequency(base,x,y,limit):
    """Check all 7776 angles of selected permutations by another formula."""
    from frequency import P
    a,b=harmonics(grid()[0])
    # Multiplying rounded test rows by one angle at a time costs little here.
    # On these rows validate all signed 64-bit sums before taking them.
    need(2*np.max(abs(x).sum(axis=1))<2**62 and np.max(abs(y).sum(axis=1))<2**62,
         "test rows fit")
    ca=x@a.T
    cb=y@b.T
    # Python integers give a separate, high-precision upper enclosure.
    pulse=1<<70
    root=isqrt(3*pulse*pulse)
    high=[]
    for cost,u,v in zip(base.tolist(),ca.tolist(),cb.tolist()):
        high.append([(i*pulse+j*root+max(j,0)-2*cost*D*pulse +
                      4*D*pulse-1)//(4*D*pulse) for i,j in zip(u,v)])
    high=np.array(high,np.int64)
    need(np.all(high.max(axis=1)<=limit*K+1), "phase lift above individual angles")
    thresholds=[int(high.min()),int(high.max()),int(high.mean()),goal()*K]
    for t in thresholds:
        chosen=prune(base,x,y,t)
        need(np.all(chosen|(high<=t)), "no discarded high angles")
        need(np.all((~chosen)|(high>=t-(2*x.shape[1]*D//P))), "filter tightness")
    return high


def complex_rows(items):
    return np.array([complex(a.lo/S,b.lo/S) for a,b in items])


def orientation_checks():
    """Check transformed 10 m fields against Cartesian ranges and hardware."""
    from transport import realization
    from classes import MODES, TRIAL
    i,j=np.indices((10,10)).reshape(2,-1)
    xyz=np.column_stack(((i-4.5)/120,(j-4.5)/120,np.zeros(100)))
    t=np.deg2rad(50)
    z=np.deg2rad(np.arange(6)*18)
    unit=np.column_stack((np.sin(t)*np.cos(z),np.sin(t)*np.sin(z),
                          np.cos(t)*np.ones(6)))
    low=np.linalg.norm(xyz+[10.,0.,0.],axis=1)
    high=np.linalg.norm(xyz[None]-10*unit[:,None,:],axis=2)
    h=np.exp(-80j*np.pi*(low+high-20))
    a=np.exp((2j*np.pi/3)*(unit[:,:2]@np.stack((i,j))))
    prices=np.zeros((K,K),complex)
    for ix in range(K):
        r=SUGGESTIONS[ix] if ix<3 else SUGGESTIONS[5-ix][::-1]
        prices[ix,np.arange(6)!=ix]=np.array([complex(*v) for v in r])*PROFILE[0]/10000
    tax=np.sum(abs(prices)**(4/3),axis=1)
    def root(x):
        return ((float(x)**(1/3)-tax)**3/4.096e-6)**.25
    gain=20*np.array([4,5,6,6,5,4])/root(130)
    W=gain[:,None]*(np.eye(K)-prices)
    base=cartesian(PROFILE)
    need(np.max(abs(base-W@a))<1.e-11 and abs(ETA.lo/S-4.096e-6)<1.e-19,"planar prices")
    u=np.exp(.57j*np.arange(100)**2)
    v=np.exp(.37j*np.arange(64)**2)
    def compose(x,y):
        data=np.tile(x,(9,1))
        data[np.arange(9)[:,None],WINDOW]*=y
        return data
    actual=compose(u,v)
    count=0
    for mode in MODES:
        rows=(a if mode=="planar" else h if mode=="phase" else 100*h/(low*high))
        for trans,flip in ((False,False),(False,True),(True,False),(True,True)):
            def move(n):
                grid=np.arange(n*n).reshape(n,n)
                if trans:
                    grid=grid.T
                if flip:
                    grid=grid[::-1,::-1]
                return grid.ravel()
            def conjugate(x):
                return x.conj() if flip else x
            dx=conjugate(u[move(10)])
            dy=conjugate(v[move(8)])
            slots=compose(dx,dy)
            need(np.max(abs(slots-conjugate(actual[move(3)][:,move(10)])))<1.e-14,
                 "hardware under orientation")
            targets=np.arange(K)[::-1] if trans else np.arange(K)
            sig=conjugate(rows[targets]@actual[move(3)].T)
            echo=4.096e-6*abs(sig)**4
            snr=echo/(1+(1-np.eye(K))@echo)
            check=(4.096e-6*abs(sig-prices@sig)**4)**(1/3)+tax[:,None]
            need(np.all(snr<=check**3+1.e-9),"individual interference upper bounds")
            if mode=="planar":
                continue
            cost,rotation,disk,operator=realization(PROFILE,mode,trans,flip)
            U=complex_rows(rotation)
            Q=complex_rows(disk)
            B=np.asarray([complex_rows(row) for row in operator])
            need(np.max(abs(abs(U)-1))<1.e-12 and np.max(abs(Q))<=1+1.e-12,"orientation factors")
            priced=W@(U[:,None]*sig)
            error=abs(B-base*Q).sum()/K
            computed=np.max(abs(priced-base@(slots*Q).T),axis=1).mean()
            need(np.max(abs(priced-B@slots.T))<1.e-8 and
                 abs(error-cost.hi/S)<1.e-10 and computed<=error+1.e-9,
                 "10 m residuals")
            count+=K*len(slots)
        expected=(gain*root(TRIAL)).mean()-debit(PROFILE,mode).hi/S
        reference=required(PROFILE,TRIAL,mode)/D
        need(reference<=expected+1.e-11 and expected<reference+2/D, "outward price threshold")
    return count


def complete():
    """Build actual target-to-stop tuples independently of the partition."""
    all_cases=set()
    count=0
    for st,_,_ in orbits():
        q,p,m=representatives(label(st))
        need(np.array_equal(q,st) and np.isin(m,[1,2,4]).all(),"permutation identities")
        count+=len(p)
        native=q[np.argsort(p,axis=1)]
        mirror=native[:,::-1]
        reverse=3*(mirror%3)+mirror//3
        for i,expected in enumerate(m):
            own={tuple(x)for x in (native[i],8-native[i],reverse[i],8-reverse[i])}
            need(len(own)==expected and not (own & all_cases),"unique orbit")
            all_cases.update(own)
    need(count==15144 and len(all_cases)==60480,"all injections")
    return count,len(all_cases)


def exercise():
    count,whole=complete()
    seen=0
    stops,all_perms,_=by_label("012356")
    hard=np.argsort(np.array([6,3,0,1,2,5]))
    perms=np.vstack((hard, all_perms[0], all_perms[-1], all_perms[233]))
    integer,raw=inputs()
    limits,base,x,y=bound(integer[perms],stops,detail=True)
    tested=test_frequency(base,x,y,limits[:,1])
    group=Group(raw,stops,perms)
    fields=cartesian(PROFILE)
    subset=np.array([0,71,151,1234,2039,3981,5460,7101,7775])
    angles=grid()[0][subset]
    for idx,perm in enumerate(perms):
        ids=np.full(len(angles),idx,int)
        entries=group.entries(ids,angles)
        a=group.cap(ids,entries)/D
        v=Envelope(raw[perm],stops)(angles)/D
        need(np.max(abs(v-a))<.02,"independent angle formula")
        disk=2*finish(stops,group.work,entries,12)/D
        matrix=2*upper(group.work,stops,entries,48)/D
        b=np.exp((2j*np.pi/6)*angles)
        # Lower bounds by coordinate ascent. The inequalities must hold
        # at every iterate, even without stationarity.
        t=np.exp(.47j*np.arange(64)[None,:]**2)
        rows=WINDOW[stops]
        ix=np.arange(K)[:,None]
        warm=b[:,:,None]*fields[perm][None]
        for turn in range(8):
            cell=warm.copy()
            cell[:,ix,rows]*=t[:,None,:]
            combined=cell.sum(axis=1)
            direct=abs(combined).sum(axis=1)
            high=np.minimum.reduce((a,v,disk,matrix,tested[idx,subset]/D))
            need(np.all(direct<=high+1e-8) and np.all(direct<=K*limits[idx,1]/D+1e-8),
                 "feasible phases below all caps")
            first=np.exp(-1j*np.angle(combined))
            update=(warm[:,ix,rows]*first[:,rows]).sum(axis=1)
            t=np.exp(-1j*np.angle(update))
            seen+=len(angles)
    return dict(classes=count,injections=whole,frequency_terms=int(tested.size),
                direct_controls=seen,distance_fields=orientation_checks())
