"""Independent Python gates for a MATLAB native realization, including AO budgets."""
import hashlib
import numpy as np
from instant import need,close,physical,terminal,REL,GRAD,TARGET
from records import stop,review,package,ORDER,SOURCE
from archive import state_digest
from rebuild import decode,norm
from two_phase import derivative
from check_new import gates,terminal_error


def matrix(x,n):
    a=np.atleast_2d(x)
    need(a.ndim==2 and a.shape[1]==n and np.isfinite(a).all(),'step diagnostics')
    return a.tolist()


def diagnostics(active,phase=None):
    upper=max(x[1]for x in active)
    bound=max(x[2]for x in active)
    calls=len(active)
    if phase:
        need(len(phase)==calls,'paired outer steps')
        calls+=len(phase)
        upper=max(upper,max(max(x[1],-x[2])for x in phase))
        bound=max(bound,max(x[7]-x[6]for x in phase))
    return [upper,bound,0,calls]


def initial(f,q,name,phase):
    W=decode(q[name])
    _,rate=terminal_error(f,W,phase,None)
    A=f['direct'] if phase is None else f['direct']+np.einsum('umk,m->uk',f['cascade'],phase)
    R=np.vstack((A,f['nhu']))@W
    diag=np.diag(R).copy()
    np.fill_diagonal(R,0)
    sinr=abs(diag)**2/(1+np.sum(np.abs(R)**2,axis=1))
    err=norm(sinr-np.r_[np.full(6,.001),np.full(10,TARGET)])
    power,lower,gap,steps,reported=q[name+'_check']
    close(power,float(np.sum(abs(W)**2)),'initial power')
    close(power-lower,gap,'initial dual')
    need(-1e-8<=gap<1e-7 and steps in range(1,81)and 0<=reported<1e-8 and err<1e-8,'initial SOCP')
    need(min(diag.real)>0 and norm(diag.imag)<1e-8,'positive diagonal')
    return rate,gap


def stopping(d,phase=False):
    need(d['iteration_cap']==(5000 if phase else 200),'native cap')
    need(d['threshold']==(GRAD if phase else REL),'native threshold')
    test=d['final_residual']<=GRAD if phase else d['final_residual']<REL
    need(d['converged']==test,'recorded stopping result')
    need(d['stop_rule']==('Riemannian_gradient_norm'if phase else 'signed_relative_objective_increase'),'rule')
    return test


def channel(q):
    f={k:decode(q[k])for k in ('direct','nhu','cascade','phi0')}
    f['noise']=1.
    for k,shape in zip(('direct','nhu','cascade','phi0'),[(6,16),(10,16),(6,25,16),(25,)],strict=True):
        need(f[k].shape==shape and np.isfinite(f[k]).all(),'geometry arrays')
    need(norm(abs(f['phi0'])-1)<1.e-11,'initial phases')
    return f


def ascent(f,y):
    seq=y['trace'];cuts=y['halvings'];phi=decode(y['phi'])
    v,d=derivative(f,phi)
    close(v,seq[-1],'terminal phase')
    close(derivative(f,f['phi0'])[0],seq[0],'initial phase')
    need(len(seq)==len(cuts)+1 and np.isfinite(seq).all(),'phase length')
    need(min(cuts)>=0 and max(cuts)<50 and all(int(k)==k for k in cuts),'Armijo sequence')
    need(min(np.diff(seq))>=-1e-10,'phase ascent')
    diff=abs(float(np.linalg.norm(d))-y['residual'])
    need(diff<1e-10 and 0<=y['scalar_max_error']<1e-10,'independent derivative')
    need((np.linalg.norm(d)<=GRAD)==(y['residual']<=GRAD),'gradient decision')
    return [seq[0],seq[-1],float(min(np.diff(seq)))],max(diff,y['scalar_max_error'])


def inspect(q):
    f=channel(q)
    phase=q['phase'];phi=decode(phase['phi'])
    a,g=initial(f,q,'initial',f['phi0'])
    b,h=initial(f,q,'direct_initial',None)
    for k,v in [('AO',a),('RandRIS',a),('NoRIS',b)]:
        close(v,q[k]['history'][0],'native initial rate')
    _,c=terminal_error(f,decode(q['initial']),phi,None)
    close(c,q['TwoStage']['history'][0],'fixed beam input')
    z,err=ascent(f,phase)
    need(len(phase['halvings'])==phase['stop']['iterations'],'phase steps')
    close(phase['residual'],phase['stop']['final_residual'],'phase residual')
    phase_ok=stopping(phase['stop'],True)
    history=[];checks=[];obs=[];errors=[]
    for k in ORDER[:4]:
        y=q[k]
        y['active']=matrix(y['active'],9)
        if k=='AO':
            y['phase']=matrix(y['phase'],13)
            need(all(0<=x[-1]<=120*26 and int(x[-1])==x[-1]for x in y['phase']),'SDP steps')
        checks.append(diagnostics(y['active'],y.get('phase')))
        s=stop(y['history'])
        need(s[0]==y['stop']['iterations'] and terminal(s)==stopping(y['stop']),'beam steps')
        close(s[1],y['stop']['final_residual'],'beam stop')
        if k=='TwoStage':
            s[4:]=[phase['residual'],len(phase['halvings'])]
            need(terminal(s)==(phase_ok and y['stop']['converged']),'two-stage decision')
        history.append(s)
        obs.append(y['observation'])
        choice={'AO':decode(q['AO']['phi']),'TwoStage':phi,'RandRIS':f['phi0'],'NoRIS':None}[k]
        errors.append(terminal_error(f,decode(y['w']),choice,obs[-1])[0])
    y=q['AO']
    for budget in (20,100):
        e=y['endpoints'][f'b{budget}']
        need(bool(e)==(history[0][0]>=budget),'native budget state')
        e=e or y
        obs.append(e['observation'])
        checks.append(diagnostics(y['active'][:budget],y['phase'][:budget]))
        errors.append(terminal_error(f,decode(e['w']),decode(e['phi']),obs[-1])[0])
    rec=package(q['index'],obs,checks,history)
    stats=gates(q)
    stats['newton_steps']=stats.pop('secondary_search')
    stats.update(signal_error=max(errors),derivative_error=err,initial_gap=max(g,h),
                 halvings=sum(phase['halvings']),warm_retries=int(sum(x[-1]for k in ORDER[:4] for x in q[k]['active'])))
    rec.update(traces=[q[k]['history']for k in SOURCE],phase=z,kind='new',verified=stats,
               cpu=[q['elapsed'][j]for j in (0,1,4,5,2,3)],
               rng=dict(before=state_digest(q['before']),after=state_digest(q['after']),start=z[0]))
    need(review(rec,q['index'])==all(q['stops'])and q['stops']==list(map(terminal,history)),'native stops')
    return rec


def extension(q,v):
    f=channel(q);y=v['phase'];base=q['phase']
    need(q['index']==v['index'] and base['residual']>GRAD and q['TwoStage']['stop']['converged'],'supplement')
    exact=np.frombuffer(bytes.fromhex(''.join(base['exact'])),dtype='>f8')
    need(norm(exact[:25]+1j*exact[25:50]-decode(base['phi']))<1e-13,'resumed phase')
    need(norm(exact[50:]-base['trace'])<1e-12 and norm(exact[50:]-y['trace'][:5001])<1e-12
         and y['halvings'][:5000]==base['halvings'] and v['prefix_error']==0,'preserved phase trajectory')
    bounds,err=ascent(f,y)
    need(y['residual']<=GRAD and 5000<len(y['halvings'])<=100000,'supplement stop')
    w=v['TwoStage'];active=matrix(w['active'],9)
    step=stop(w['history'])
    need(terminal(step)and stopping(w['stop'])and len(active)==step[0]==w['stop']['iterations'],'supplement beam')
    close(step[1],w['stop']['final_residual'],'supplement QT stop')
    phi=decode(y['phi'])
    _,r=terminal_error(f,decode(q['initial']),phi,None)
    close(r,w['history'][0],'initial extended beam')
    for a,b,row in zip(w['history'][:-1],w['history'][1:],active,strict=True):
        gap,primal,qt,res,protect,t,actual,n,fail=row
        need(0<=gap<=1e-7 and 0<=primal<1e-8 and 0<=qt<1e-8 and protect>=-1e-8,'supplemented QT')
        need(res>=0 and t>=a-1e-6 and actual>=t-1.e-8 and n in range(60) and fail in (0,1),'supplemented checks')
        close(actual,b,'QT rates')
    e,_=terminal_error(f,decode(w['w']),phi,w['observation'])
    return dict(index=q['index'],signal_error=e,derivative_error=err,qt=w['history'],phase_range=bounds[:2],
                checks=diagnostics(active),iterations=len(y['halvings']),residual=y['residual'],prefix_error=0,
                phase_f64_sha256=hashlib.sha256(np.array(y['trace'],dtype='<f8').tobytes()).hexdigest(),
                observation=w['observation'],minimum_increase=bounds[2],max_gap=max(row[0]for row in active))
