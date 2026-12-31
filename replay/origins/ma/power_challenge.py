"""Power-simplex challenger for fixed MRT, with active-stream restarts.

A zero beam amplitude can have zero amplitude derivative despite a strictly
positive power derivative. Re-check the result directly in power variables.
This support search is still local on each face of the simplex.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from channels import require

STEPS = 48
TOL = 1.e-5
LIMIT = 160
LN2 = np.log(2.)


def data(h):
    v = h/np.linalg.norm(h, axis=1, keepdims=True)
    a = abs(h.conj().swapaxes(1,2) @ v)**2
    c = a + 1.
    d = np.diagonal(a, axis1=1, axis2=2).copy()
    return v, c, d


def terms(c, d, x):
    # Rows of c include the common noise term since sum(x)=1.
    total = np.einsum("bij,btj->bti",c,x)
    signal = d[:,None,:]*x
    other = total-signal
    rate = np.log1p(signal/other).sum(axis=-1)/LN2
    target = d[:,None,:]/other
    penalty = np.einsum("bij,bti->btj",c,signal/(other*total))
    return rate, target, penalty


def polish(c, d, p):
    """Maximize on the full simplex using exact constrained derivatives."""
    def f(x):
        # Keep additive unit noise explicit for SLSQP line search trials.
        s = d*x
        y = 1+(c-1)@x
        z = y-s
        rate = np.log1p(s/z).sum()
        grad = d/z-(c-1).T@(s/(y*z))
        return -rate/LN2,-grad/LN2
    ones = np.ones_like(p)
    const = dict(type="eq",fun=lambda x:x.sum()-1., jac=lambda x:ones)
    result = minimize(f,p,method="SLSQP",jac=True,constraints=[const],
                      bounds=[(0.,1.)]*len(p), options=dict(maxiter=LIMIT,ftol=5.e-14))
    z = np.maximum(0.,result.x)
    require(np.isfinite(z).all() and z.sum()>0, "nonnegative power candidate")
    z = z/z.sum()
    if f(z)[0] > f(p)[0]:
        z = p
    return z,int(result.nit),int(result.status)


def newton(c, d, p):
    """Maintain exact zeros. Switch faces when an inactive stream can help."""
    b = c.copy()
    np.fill_diagonal(b, 1.)
    eye = np.eye(len(p))
    x = p.copy()
    for i in range(25):
        total, other = c@x, b@x
        C, B = c/total[:,None], b/other[:,None]
        grad = (C-B).sum(axis=0)/LN2
        value = np.log2(total/other).sum()
        gap = grad.max()-grad@x
        if gap < TOL/100:
            return x,i,True
        support = np.flatnonzero(x>0)
        pivot = int(np.argmax(x))
        candidate = int(np.argmax(grad))
        move = eye[candidate]-x
        if len(support) >= 2 and grad[support].max()-grad@x > TOL/100:
            R = eye[support[support!=pivot]]-eye[pivot]
            curvature = (R@(B.T@B-C.T@C)@R.T)/LN2
            if np.linalg.eigvalsh(curvature)[-1] < -1e-10:
                delta = R.T@np.linalg.solve(-curvature,R@grad)
                if grad@delta > 0:
                    move = delta
            else:
                # Drop an unhelpful stream by a pairwise feasible direction.
                leaving = support[np.argmin(grad[support])]
                move = eye[candidate]-eye[leaving]
        negative = move<0.
        if not np.any(negative):
            break
        step = min(1.,np.min(-x[negative]/move[negative]))
        if step <= 0:
            break
        slope = grad@move
        for _ in range(30):
            trial = np.maximum(0.,x+step*move)
            trial[trial<1e-15] = 0.
            trial /= trial.sum()
            v = np.log2((c@trial)/(b@trial)).sum()
            if v >= value+1e-4*step*slope-2e-13:
                x = trial
                break
            step *= .5
        else:
            break
    return x,i+1,False


def compete(h, previous):
    v,c,d = data(h)
    count,m = d.shape
    require(m<=7, "support restart scope")
    masks = np.arange(1,2**m)[:,None] & (1<<np.arange(m))
    starts = (masks>0).astype(float)
    starts /= starts.sum(axis=1,keepdims=True)
    x = np.broadcast_to(starts,(count,)+starts.shape)
    before = np.sum(abs(previous)**2,axis=1)
    old = terms(c,d,before[:,None])[0][:,0]
    best = before.copy()
    worst = 0.
    fallback = 0
    caps = status = steps = face_steps = attempts = 0
    for a in range(0,count,64):
        ids = slice(a,a+64)
        q = x[ids]
        initial = None
        for _ in range(STEPS):
            r,u,w = terms(c[ids],d[ids],q)
            if initial is None:
                initial = r
            updated = q*(u/w)**2
            q = updated/updated.sum(axis=2,keepdims=True)
        r = terms(c[ids],d[ids],q)[0]
        worst = min(worst,float((r-initial).min()))
        k = np.arange(len(q))
        j = r.argmax(axis=1)
        best[ids] = np.where((r[k,j]>old[ids])[:,None],q[k,j],best[ids])
    require(worst>=-1e-9, "face search descent")
    r,u,w = terms(c,d,best[:,None])
    gap = ((u-w)/LN2)[:,0].max(axis=1)
    for i in np.flatnonzero(gap>TOL):
        best[i], length, hit = newton(c[i],d[i],best[i])
        face_steps += length
        attempts += 1
        if not hit:
            best[i], length, code = polish(c[i],d[i],best[i])
            steps += length
            status += int(code!=0)
            caps += int(length>=LIMIT)
            fallback += 1
            best[i], length, hit = newton(c[i],d[i],best[i])
            face_steps += length
    r,u,w = terms(c,d,best[:,None])
    value = r[:,0]
    grad = ((u-w)/LN2)[:,0]
    error = (grad*best).sum(axis=1)
    gap = grad.max(axis=1)-error
    require(np.min(best)>=0 and np.max(abs(best.sum(axis=1)-1))<1e-10, "power simplex")
    require(np.isfinite(grad).all() and np.max(abs(error))<1e-8, "directional derivative")
    require((value-old).min()>-1e-8, "original rates retained")
    log = dict(faces=len(starts), updates=STEPS, worst_ascent=worst,
               improved=int(np.sum(value>old+1e-8)), gain=float((value-old).mean()),
               polished=attempts, face_steps=face_steps, fallback=fallback,
               steps=steps, status=status, caps=caps,
               failed=int((gap>TOL).sum()), gap=float(gap.max()), tolerance=TOL)
    return v*np.sqrt(best)[:,None,:], value, log
