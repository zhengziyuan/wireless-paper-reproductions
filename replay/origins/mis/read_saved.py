"""Optional adapters for numerical arrays from two earlier studies.

Historical inputs are not required to run the experiments. Only numeric
properties are inspected. Neither input scripts nor callbacks are run.
"""
from io import BytesIO
import math
import numpy as np
from scipy.io import loadmat,whosmat


def need(ok,tag):
    if not ok:raise ValueError(tag)


def earlier(raw):
    names={'K_users','beta1','beta2','Xi_k','iota_k','phi','theta','eta_p3','SNR','xi',
           'P_tot','user_theta','d_MIS','lambda','alpha1','alpha2','sigma_square'}
    types={k:t for k,shape,t in whosmat(BytesIO(raw))if k in names}
    need(set(types)==names and all(v in ('double','single') or (k=='xi'and v=='sparse')
          for k,v in types.items()),'numeric five-terminal input')
    q=loadmat(BytesIO(raw),variable_names=sorted(names))
    x=q['xi'].toarray().real
    w=q['phi'].ravel();v=q['theta'].ravel();t=q['Xi_k']
    need(int(q['K_users'].item())==5 and len(w)==36 and len(v)==16 and t.shape==(36,36,5),'shape')
    G=np.zeros((5,9))
    for i in range(3):
        for j in range(3):
            y=w.copy().reshape(6,6)
            y[i:i+4,j:j+4]*=v.reshape(4,4)
            d=y.ravel()
            for k in range(5):
                G[k,i*3+j]=q['iota_k'][k,0]*np.vdot(d,t[:,:,k]@d).real
    best=float(np.min(G.max(axis=1)))
    actual=float(np.min((G*x).sum(axis=1)))
    need(actual<=best+1.e-5,'schedule dominance')
    S=q['SNR'].real
    return dict(users=5,first=[6,6],second=[4,4],power=q['P_tot'].item(),
          wavelength=q['lambda'].item(),spacing_ratio=q['d_MIS'].item()/q['lambda'].item(),
          angle_deg=np.degrees(q['user_theta'].ravel()).tolist(),incident_factor=q['beta1'].item(),
          terminal_factor=q['beta2'].ravel().tolist(),multipliers=q['iota_k'].ravel().tolist(),
          endpoint=float(q['eta_p3'].item()),matched=actual+1.,exact_assignment=best+1.,
          snr_gap=float(np.max(abs(G-S))),modulus=float(max(max(abs(abs(w)-1)),max(abs(abs(v)-1)))),
          simplex=float(max(np.max(abs(x.sum(axis=1)-1)),-x.min())),objective_gap=abs(q['eta_p3'].item()-1.-actual))


def visit(q):
    if isinstance(q,list):
        for t in q:yield from visit(t)
    if isinstance(q,dict):
        yield q.get('type'),q.get('properties',{})
        yield from visit(q.get('children'))


def pattern(raw):
    key='hgS_070000'
    q=loadmat(BytesIO(raw),simplify_cells=True,variable_names=[key])[key]
    series=list(visit(q))
    [p]=[v for k,v in series if k=='surface']
    [m]=[v for k,v in series if k=='graph2d.lineseries']
    value=p['CData'];x=p['XData'];y=p['YData']
    need(x.shape==y.shape==value.shape==(100,120) and np.isfinite(value).all() and abs(value.max())<1.e-10,'export')
    position=np.unravel_index(np.argmax(value),value.shape)
    goal=(float(m['XData']),float(m['YData']))
    near=np.unravel_index(np.argmin((x-goal[0])**2+(y-goal[1])**2),value.shape)
    need(np.max(abs(np.linspace(30,105,120)-x))<1.e-8 and
         np.max(abs(np.linspace(24,84,100)[:,None]-y))<1.e-8,'narrow sector grid')
    return dict(target=list(goal),peak=[float(x[position]),float(y[position])],nearest_db=float(value[near]),
                minimum_db=float(value.min()),samples=int(value.size))
