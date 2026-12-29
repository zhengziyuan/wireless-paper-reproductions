"""Independent derivatives and stopping checks for the instantaneous two-stage design."""
import math
import numpy as np
from rebuild import decode,evaluate,norm
from instant import need,physical,close,numerical,REL,GRAD


def derivative(scene, x):
    """Derivative with respect to phase angles, retaining the non-idempotent factor A."""
    direct, paths, other = (scene[k] for k in ('direct','cascade','nhu'))
    c = direct + np.einsum('umk,m->uk',paths,x)
    normalized = other / np.linalg.norm(other,axis=1)[:,None]
    A = np.eye(c.shape[1]) - normalized.conj().T @ normalized
    F = c @ A
    cross = c @ c.conj().T
    np.fill_diagonal(cross,0)
    score = np.vdot(F,F).real - .5*np.vdot(cross,cross).real
    grad = F @ A.conj().T - cross @ c
    d = 2*np.real(1j*x*np.einsum('uk,umk->m',grad.conj(),paths))
    return float(score),d


def verify(f,item):
    x,w = decode(item['phi']),decode(item['w'])
    need(x.shape==(25,) and w.shape==(16,16) and norm(abs(x)-1)<1e-11,'geometry')
    v,g=derivative(f,x)
    need(len(item['phase_range'])==2,'phase endpoints')
    close(item['phase_range'][0],derivative(f,f['phi0'])[0],'initial phase objective')
    close(v,item['phase_range'][-1],'terminal phase objective')
    residual=float(np.linalg.norm(g))
    need(residual<=GRAD and abs(residual-item['residual'])<1e-10,'terminal phase gradient')
    need(5000<item['iterations']<=100000,'disclosed cap supplement')
    need(item['minimum_increase']>=-1e-10 and item['prefix_error']<1e-9,'phase sequence')
    obs=item['observation']
    sinr,r,p,_=evaluate(f,x,w)
    need(physical(obs) and norm(sinr-obs[2:])<1e-8 and abs(p-obs[0])<1e-8,'physical test')
    close(r,obs[1],'two-stage terminal rate')
    y=np.array(item['qt'])
    need(1<=len(y)-1<=200 and np.isfinite(y).all(),'QT length')
    d=np.diff(y)/np.maximum(abs(y[:-1]),1.e-12)
    need((d[:-1]>=REL).all() and d[-1]<REL and np.diff(y).min()>=-1e-5,'first QT stop')
    close(y[-1],r,'last QT evaluation')
    need(all(numerical(item['checks'])) and item['checks'][-1]==len(d),'QT numerical diagnostics')
    return v,residual
