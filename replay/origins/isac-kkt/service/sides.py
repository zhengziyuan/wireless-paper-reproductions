"""Test each adjacent visibility sector at a nearly grazing exponent-2 ray.

Use the value at the reported state. For each limiting slope of max(0,z)
near the gate, replace *only* dz's coefficient. Include the appropriate
one-sided inequalities in the linearized feasibility test. Keep the regular
first-order residual as a separate observable.
"""
from itertools import product
import numpy as np
from scipy.optimize import nnls
from constrained import need, derivatives, Model, field
from second_order import rotations, aperture, K0, N

TOL = 1.e-7


def combinations(A, a, free):
    if not free:
        return [None]
    # z = u.R.e3 is independent of the final rotation about the z axis.
    R, D, _ = rotations(a)
    z = A.u[0] @ R[:,2]
    normal = A.u[0] @ D[:,:,2].T
    keep = (abs(z)<=TOL) & (np.linalg.norm(normal, axis=1)>1.e-10)
    if not keep.any():
        return [None]
    Q = normal[keep]
    need(max(abs(Q[:,2]))<1.e-12, 'roll invariance')
    # Distinct angular sectors of the two-dimensional tangent plane. Faces
    # have the same directional derivative from either bordering sector.
    edges = np.arctan2(Q[:,1], Q[:,0])+np.pi/2.
    walls = np.sort(np.mod(np.r_[edges,edges+np.pi],2*np.pi))
    unique = {}
    for l,r in zip(walls, np.r_[walls[1:], walls[0]+2*np.pi]):
        if r-l < 1.e-10:
            continue
        v = np.array([np.cos((l+r)/2),np.sin((l+r)/2),0.])
        on = Q @ v > 0.
        unique[tuple(on)] = (np.flatnonzero(keep),on,Q,z[keep])
    need(unique,'angular sectors')
    return list(unique.values())


def correction(A, a, flags):
    # A partial derivative of the real voltage at a grazing direction
    # changes by the complex phasor times the slope change times dz.
    if flags is None:
        return
    ids, on, Q, z = flags
    U = A.u[0,ids]
    R = rotations(a)[0]
    phase = K0 * ((A.pos @ R.T) @ U.T + A.offset[0,ids].reshape(1,-1))
    step = (on.astype(float)-(z>0.))[:, None] * Q
    a0 = np.zeros((3,len(A.pos),A.u.shape[1]),dtype=complex)
    a0[:,:,ids] = (A.peak*np.exp(1j*phase))[None] * step.T[:,None,:]
    n = A.k
    taps = (a0[:,:,:2*n] * A.taps[0]).reshape(3,len(A.pos),n,2).sum(3)
    return np.concatenate((taps,a0[:,:,2*n:-2]),axis=2),a0[:,:,-2:]


def directional(m, state):
    x = m.x
    w,p,r = state
    need(x.enabled and x.b==2,'directional law with surface')
    var = m.encode(*state)
    regular = m.conditions(var)
    sides = [combinations(A,r[j:j+3],bool(m.free[j])) for j,A in ((0,x.bs),(3,x.ris))]
    out = dict(norm=regular, count=1, near=0, largest_cosine=0., spread=0.)
    if all(t[0] is None for t in sides):
        return out
    F,D,second,z,active = field(x,0,p,r)
    H,B,_ = aperture(x.bs,0,r[:3],bool(m.free[0]))
    R,T,_ = aperture(x.ris,0,r[3:],bool(m.free[3]))
    V = T[0].conj().T
    U = B[0]*x.cross[0]
    A = R[0]*p[:,None]
    rg = m.s
    d = np.eye(len(var))
    P = d.copy()
    P[:m.n,:m.n] -= np.outer(var[:m.n],var[:m.n])
    angles = r[m.free]
    bound = x.limits[m.free]
    pool = []
    for left,right in product(*sides):
        Q = D.copy()
        offset = N
        ext, slack = [], []
        for j,packet in enumerate((left,right)):
            if not m.free[3*j]:
                continue
            if packet is not None:
                indices,on,normal,values = packet
                delta = correction((x.bs,x.ris)[j],r[3*j:3*j+3],packet)
                if j==0:
                    change = delta[0] + (delta[1]*x.cross[0]) @ (V @ A)
                else:
                    change = U @ (delta[1].conj().transpose(0,2,1) @ A + V @ (delta[0]*p[None,:,None]))
                Q[offset:offset+3] += change
                rows = np.zeros((len(indices),len(P)))
                start = rg+offset-N
                rows[:,start:start+3] = np.where(on[:,None],-1.,1.)*normal
                ext.append(rows)
                slack.extend(abs(values))
            offset += 3
        value, J, _ = derivatives(x,*state,packet=(F,Q,second,z,active))
        need(max(abs(value-m.values)) < 1.e-8, 'current value unchanged')
        g = P @ J[0]
        C = np.vstack((-J[1:]/m.level[:,None],d[rg:],-d[rg:],*ext)) @ P
        gaps = np.r_[m.gaps,bound-angles,bound+angles,slack]
        live = gaps < 1.e-6
        lam,e = nnls(C[live].T,g,maxiter=800)
        # Branch walls are linearized at the limiting contact. A tiny
        # nonzero cosine contributes its own complementarity defect.
        pool.append(float(max(e,max(abs(gaps[live]*lam)),abs(m.norm(var)),-min(gaps))))
    out.update(norm=max(pool), count=len(pool), near=len(slack), largest_cosine=float(max(slack)),
               spread=max(pool)-min(pool))
    return out
