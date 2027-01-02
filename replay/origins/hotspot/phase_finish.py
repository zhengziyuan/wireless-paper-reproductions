"""Resolve very small phase steps with cancellation-free score differences.

The two-stage surrogate is F(C) = tr(C A C*) - ||off(C C*)||_F²/2.
When C changes by D, form the difference in the off-diagonal Gram matrix
directly. No subtraction of two full surrogate values is necessary.
Only the residual exceptions of transfer_audit are visited. The initial
measurement and every failed stopping test remain in the archived data.
"""
from pathlib import Path
import argparse
import numpy as np
from channel import need,link,combine
from transfer import limits,parameters,grid
from phase_design import penalty,two_eval
from instant_solver import base_power
from trust_phase import derivatives
from channel_finish import optimize
from transfer_audit import evaluate_row
from transfer_check import read

HERE=Path(__file__).resolve().parent


def difference(C,T,G,A,d):
    D=(T*(1j*np.sin(d)-2*np.sin(d/2)**2))@G
    mask=1.-np.eye(C.shape[0])
    V=D@C.conj().T
    change=(V+V.conj().T+D@D.conj().T)*mask
    O=(C@C.conj().T)*mask
    # Factor out D before summation. This also avoids cancellation
    # between the linear energy term and the linear interference term.
    linear=2*np.vdot(C@A-O@C,D).real
    more=np.vdot(D@A-O@D,D).real-.5*np.vdot(change,change).real
    return float(linear+more)


def residuals(root):
    todo=[]
    for f in sorted((root/'transfer-limits').glob('cases-*.json')):
        for v in read(f):
            if v['passed']:continue
            need(v['matched'] and v['status']=='tolerance' and v['phase'] and
                 not v['phase']['passed'] and v['phase']['curvature']<0.,'exclusive phase miss')
            todo.append(v)
    return sorted(todo,key=lambda x:(x['case'],x['draw'],x['method']))


def finish(v,root):
    j=v['case']
    idx=v['draw']
    panel,index=grid()[j]
    q=read(root/f'transferred/case-{j:02d}.json')
    cfg=parameters(panel,index)
    u=cfg['user']
    k=16-u
    par=cfg['params']
    a=np.array([v['angles']])
    w=np.array([v['shares']])
    h,g,b,_=link(cfg,idx,idx+1)
    c=v['phase']['voltage']
    A=penalty(h*c,k)
    T=b*np.exp(1j*a[:,None,:])
    C=combine(h,g,b,a)[:,k:]*c
    _,gradient,hessian=derivatives(C,g*c,T,A)
    norm0=float(np.linalg.norm(gradient))
    cur0=float(np.linalg.eigvalsh(hessian[0]).max())
    need(norm0>1.e-6 and cur0<0.,'negative curvature at the archived return')
    dx=np.linalg.solve(-hessian[0],gradient[0])
    t=a+dx[None]
    # Account for rounding in addition to the actual stored phase.
    step=(t-a)[0]
    inc=difference(C[0],T[0],g[0]*c,A[0],step)
    model=float((gradient[0]+.5*hessian[0]@step)@step)
    need(inc>0 and abs(inc-model)<.01*inc,'improving Newton correction')
    z,y,parts=two_eval(h*c,g*c,b,t,A)
    _,s,hess=derivatives(combine(h,g,b,t)[:,k:]*c,g*c,
                         b*np.exp(1j*t[:,None,:]),A)
    norm=float(np.linalg.norm(s))
    top=float(np.linalg.eigvalsh(hess[0])[-1])
    need(max(norm,top,np.linalg.norm(y))<1.e-6,'original phase threshold')
    phase=dict(passed=True,norm=norm,curvature=top,steps=v['phase']['steps']+1,voltage=c)
    with limits(par['P_T'],par['protected']):
        evaluate_row(cfg,v,q)
        p=base_power(h,k,True)
        r=optimize((h,g,b,p),t,w,v['method'])
        need(r['status']=='tolerance','power gap')
        new=dict(v,**r,phase=phase,passed=True)
        evaluate_row(cfg,new,q)
    return dict(new,norm0=norm0,curvature0=cur0,move=float(np.linalg.norm(step)),
                improvement=inc,predicted=model,fraction=inc/float(parts[0]),
                rate_change=new['rate']-v['rate'])


def update(root=HERE):
    return [finish(v,root)for v in residuals(root)]


def check(data,root=HERE):
    rows=residuals(root)
    errors=[]
    for v,s in zip(rows,data,strict=True):
        key=s['case']
        need(all(v[n]==s[n] for n in ('case','method','draw','panel','index','original')),
             'undisturbed input')
        q=read(root/f'transferred/case-{key:02d}.json')
        cfg=parameters(*grid()[key])
        k=16-cfg['user']
        p=cfg['params']
        i=s['draw']
        with limits(p['P_T'],p['protected']):
            evaluate_row(cfg,v,q)
            line=evaluate_row(cfg,s,q)
        h,g,b,_=link(cfg,i,i+1)
        a=np.array([v['angles']])
        t=np.array([s['angles']])
        c=v['phase']['voltage']
        T=b*np.exp(1j*a[:,None,:])
        C=combine(h,g,b,a)[:,k:]*c
        A=penalty(h*c,k)
        _,d,H=derivatives(C,g*c,T,A)
        step=(t-a)[0]
        inc=difference(C[0],T[0],g[0]*c,A[0],step)
        pred=float(step@(d[0]+.5*H[0]@step))
        norm=float(np.linalg.norm(d))
        need(inc>0 and abs(inc-s['improvement'])<=.01*inc and
             abs(pred-s['predicted'])<=.01*inc and abs(pred-inc)<.01*inc,'objective gain')
        need(abs(s['rate_change']+v['rate']-s['rate'])<1.e-9 and
             abs(np.linalg.norm(step)-s['move'])<1.e-14,'effect')
        need(abs(s['norm0']-norm)<1.e-7 and norm>1.e-6 and
             np.linalg.norm(H[0]@step+d[0])<.01*norm and line['passed'],'Newton equation')
        errors.append(line['max_error'])
    return dict(states=len(errors),error=max(errors),max_phase_norm=max(r['phase']['norm']for r in data),
                rate_effect=max(abs(r['rate_change'])for r in data))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--solve',action='store_true')
    rec=update()if cli.parse_args().solve else read(HERE/'phase-corrections.json')
    print(check(rec))
