"""Check the compact solver histories and all available terminal states."""
import numpy as np
from archive import advance
from two_phase import derivative
from instant import need,physical,close
from rebuild import scene,decode,norm
from records import fresh,review,ORDER


def terminal_error(f,w,phi,obs):
    direct=f['direct']
    if phi is not None:
        need(phi.shape==(25,) and norm(abs(phi)-1)<1e-10,'unit phases')
        direct=direct+np.tensordot(f['cascade'],phi,axes=(1,0))
    need(w.shape==(16,16) and np.isfinite(w).all(),'beams')
    signals=np.stack([np.abs(row@w)**2 for row in np.vstack((direct,f['nhu']))])
    s=np.array([row[i]/(1+np.delete(row,i).sum())for i,row in enumerate(signals)])
    power=float(np.sum(abs(w)**2))
    rate=float(np.log1p(s[:6]).sum()/np.log(2))
    test=[power,rate,*s.tolist()]
    need(physical(test),'independent terminal conditions')
    err=0. if obs is None else norm(np.array(test)-obs)
    need(err<1e-8,'signal or power mismatch')
    return err,rate


def gates(states):
    kept=0;active_max=0.;phase_max=0.;rank=0;others=0;alternative=0
    for method in ORDER[:4]:
        w=states[method]
        y=w['history']
        is_ao=method=='AO'
        need(len(y)-1==len(w['active']) and (not is_ao or len(w['phase'])==len(y)-1),'step count')
        for j,(before,after,row) in enumerate(zip(y[:-1],y[1:],w['active'],strict=True)):
            gap,primal,qt,res,protect,minorant,actual,it,fail=row
            need(0<=gap<=1e-7 and 0<=primal<1e-8 and 0<=qt<1e-8 and protect>=-1e-8,'active solve')
            need(res>=0 and minorant>=before-1e-6 and actual>=minorant-1.e-8,'active tangent')
            need(it in range(60) and fail in (0,1),'optimizer history')
            kept+=1
            active_max=max(active_max,gap)
            if is_ao:
                dual,diag,ev,mn,root,unit,f,rounded,base,k,out,r,alt=w['phase'][j]
                need(0<=dual<=1e-7 and ev>=-1e-11 and diag<1e-11 and mn>=-1e-12,'PSD proof')
                need(root<1e-10 and unit<1e-10 and 0<=k<=1000 and 0<=out<=1000 and 1<=r<=26,'randomization')
                need(base<=rounded+1e-8 and rounded<=f+dual+1e-7 and rounded<=after+1e-8,'projected score')
                close(base,actual,'phase tangent')
                phase_max=max(phase_max,dual)
                rank=max(rank,r)
                others+=int(r>1)
                alternative+=alt
            else:
                close(after,actual,'active evaluation')
    return dict(qt_calls=kept,qt_gap=active_max,sdp_gap=phase_max,maximum_rank_columns=rank,
                rank_above_one=others,secondary_search=alternative)


def verify(cfg,previous,q):
    i=q['index']
    need(q['prior']==previous,'RNG handoff')
    meta=advance(cfg,previous,q['after'])
    f,_=scene(cfg,previous)
    rec=fresh(q)
    need(review(rec,i)==all(q['passes']),'recorded decision')
    report=gates(q)
    errors=[]
    for key,use in [('initial',f['phi0']),('direct_initial',None)]:
        w=decode(q[key])
        _,start=terminal_error(f,w,use,None)
        y='AO' if key=='initial' else 'NoRIS'
        close(start,q[y]['history'][0],'initial rate')
        if key=='initial':
            close(start,q['RandRIS']['history'][0],'same phase')
            _,start=terminal_error(f,w,decode(q['phase']['phi']),None)
            close(start,q['TwoStage']['history'][0],'phase stage')
    for j,k in enumerate(ORDER):
        if j>=4:
            state=q['AO']['endpoints'][k[2:]] or q['AO']
        else:
            state=q[k]
        phase=(None if k=='NoRIS' else f['phi0'] if k=='RandRIS' else
               decode(q['phase']['phi']) if k=='TwoStage' else decode(state['phi']))
        e,_=terminal_error(f,decode(state['w']),phase,state['observation'])
        errors.append(e)
    z=q['phase']
    v,g=derivative(f,decode(z['phi']))
    close(meta['start'],z['trace'][0],'initial phase')
    close(v,z['trace'][-1],'terminal criterion')
    need(len(z['trace'])==1+len(z['halvings']) and len(z['trace'])<=5001,'phase count')
    need(min(z['halvings'])>=0 and max(z['halvings'])<50,'Armijo steps')
    need(abs(np.linalg.norm(g)-z['residual'])<1.e-10 and z['scalar_max_error']<1.e-10,'gradient')
    need(z['converged']==(np.linalg.norm(g)<=1.e-6),'gradient stop')
    close(z['residual'],rec['stops'][1][4],'recorded residual')
    report.update(signal_error=max(errors),derivative_error=z['scalar_max_error'],halvings=sum(z['halvings']))
    rec.update(verified=report,rng=meta,kind='new')
    return rec

