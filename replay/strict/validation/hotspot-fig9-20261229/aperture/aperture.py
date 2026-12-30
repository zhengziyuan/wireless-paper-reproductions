"""Compute previously missing 12 dB Figure 9 samples at the original budgets."""
import math
import numpy as np
from beam_equations import initialize,solve
from fresh import phase_step,observe,stopping,combine
from instant import need,check,close,physical,terminal,REL,SCHEMES
from rebuild import scene,stream,c2,decode,norm
from phase_matrix import optimize
from archive import state_digest
import core


def direct_record(i,old,replacement=None):
    """Use the already checked no-surface result. The random stream is shared."""
    need(old['index']==i,'direct index')
    if old['status']=='failed':
        need(replacement is not None and replacement['index']==i,'repaired index')
        d=replacement['NoRIS']
        return [d[k]for k in ('observation','checks','stops')]
    need(check(old,i),'old direct gate')
    return [old[k][2]for k in ('observations','checks','stops')]


def update(h,n,w,target,warm):
    a=core.qt_parameters(h,w,1.)
    X,r,y=solve(h,n,w,1.,100.,target,a,warm)
    obs=observe(h,n,X)
    close(obs[1],r['true_rate'],'true rate')
    close(obs[0]/100.,r['power'],'beam power')
    out=h@X
    signal=np.diag(out).copy()
    np.fill_diagonal(out,0.)
    t=1.+2.*(a.conj()*signal).real-abs(a)**2*(1.+(abs(out)**2).sum(axis=1))
    need(t.min()>0.,'QT domain')
    close(float(np.sum(np.log2(t))),r['objective'],'independent log value')
    evidence=[r[k] for k in ('absolute','primal','tightness','tangent','equations','objective','true_rate')]
    evidence.extend([r['attempts'][-1][1],len(r['attempts'])-1])
    return X,y,evidence


def beam(h,n,target,w):
    values=[observe(h,n,w)[1]]
    warm=None
    actions=[]
    for step in range(200):
        w,warm,evidence=update(h,n,w,target,warm)
        actions.append(evidence)
        obs=observe(h,n,w)
        values.append(obs[1])
        if (values[-1]-values[-2])/max(abs(values[-2]),1.e-12)<REL:break
    return dict(observation=obs,w=c2(w),history=values,active=actions,
                checks=combine(actions),stops=stopping(values))


def alternate(f,rng,w,packet):
    d,c,n,x=(f[k]for k in ('direct','cascade','nhu','phi0'))
    h=core.effective_rows(d,c,x)
    seq=[observe(h,n,w)[1]]
    acts=[];phases=[];ends={}
    warm=None;halted=False;first=1
    if 'cursor' in packet:
        k=packet['cursor']
        x=decode(k['phi']);w=decode(k['w'])
        h=core.effective_rows(d,c,x)
        seq=k['history'];acts=k['active'];phases=k['phase'];ends=k['ends']
        warm=None if k['warm'] is None else np.array(k['warm'])
        first=len(seq)
        need(first==1+len(acts)==1+len(phases),'cursor')
        close(observe(h,n,w)[1],seq[-1],'prior AO input')
    else:
        packet['cursor']=dict(history=seq,active=acts,phase=phases,ends=ends,
                              phi=c2(x),w=c2(w),warm=None)
    cur=packet['cursor']
    for j,z in enumerate(stream(rng),1):
        need(z.shape==(26,1000) and np.isfinite(z).all(),'Gaussian draw')
        if halted or j<first:continue
        if 'partial' in cur:
            pending=cur['partial']
            need(pending['index']==j,'restart phase')
            w,warm,r=decode(pending['w']),np.asarray(pending['warm']),pending['proof']
        else:
            w,warm,r=update(h,n,w,f['nhu_target'],warm)
            cur['partial']=dict(index=j,w=c2(w),warm=warm.tolist(),proof=r)
        x,obs,v=phase_step(f,w,x,z)
        close(v[8],r[6],'active/phase tightness')
        h=core.effective_rows(d,c,x)
        seq.append(obs[1]);acts.append(r);phases.append(v)
        if j in (20,100):
            ends[str(j)]=dict(observation=obs,w=c2(w),phi=c2(x),checks=combine(acts,phases))
        cur.update(phi=c2(x),w=c2(w),warm=warm.tolist())
        del cur['partial']
        halted=(seq[-1]-seq[-2])/max(abs(seq[-2]),1.e-12)<REL
    need(j==200,'draw count')
    del packet['cursor']
    return dict(observation=obs,w=c2(w),phi=c2(x),history=seq,active=acts,phase=phases,
                checks=combine(acts,phases),stops=stopping(seq),ends=ends)


def sample(cfg,i,before,after_hash,direct,packet):
    t=cfg['tuned_not_reported']
    need(t['ao_max_iterations']==t['qt_max_iterations']==200 and t['rgd_max_iterations']==5000,'caps')
    need(t['gradient_tolerance']==1.e-6 and t['relative_tolerance']==REL and t['randomization_count']==1000,'limits')
    need(t['initial_hu_sinr']==.001 and t['monte_carlo_realizations']==1000 and t['seed']==3309957,'setup')
    r=cfg['reported']
    need(r['kappa_satellite_db']==12 and r['subsurface_element_count'] in range(8000,28001,4000),'setting')
    f,rng=scene(cfg,before)
    d,c,n,x=(f[k]for k in ('direct','cascade','nhu','phi0'))
    z,_=scene(dict(cfg,reported=dict(r,subsurface_element_count=4000)),before)
    for k in ('direct','nhu','phi0','nhu_target'):
        need(np.array_equal(f[k],z[k]),'common input')
    target=f['nhu_target']
    need(f['power']==100. and f['noise']==1. and norm(target-10**.3)<1e-12,'link')
    h=core.effective_rows(d,c,x)
    if 'initial' in packet:
        w=decode(packet['initial'])
    else:
        w,cert=initialize(np.vstack((h,n)),np.r_[np.full(6,.001),target],1.,100.)
        packet.update(initial=c2(w),proof=cert)
    need(min(observe(h,n,w)[2:8])>=.001-1.e-8,'HU initial quality')
    if 'AO' not in packet:
        packet['AO']=alternate(f,rng,w,packet)
        packet['next_state']=state_digest(rng.bit_generator.state)
    need(packet['next_state']==after_hash,'after 200 draws')
    if 'phase' not in packet:packet['phase']=optimize(f)
    ph=packet['phase']
    if 'TwoStage' not in packet:
        packet['TwoStage']=beam(core.effective_rows(d,c,decode(ph['phi'])),n,target,w)
    packet['TwoStage']['stops'][4:]=[ph['residual'],len(ph['halvings'])]
    if 'RandRIS' not in packet:packet['RandRIS']=beam(h,n,target,w)
    ao=packet['AO']
    ref=dict(zip(('observation','checks','stops'),direct,strict=True))
    blocks=[ao,packet['TwoStage'],ref,packet['RandRIS']]
    for b in (20,100):
        blocks.append(ao if len(ao['history'])-1<=b else ao['ends'][str(b)])
    passes=[terminal(q['stops']) for q in blocks[:4]]
    row=dict(index=i,status='executed',flags=[True,all(passes),True,True,all(passes)],
             stops=[q['stops']for q in blocks[:4]],observations=[q['observation']for q in blocks],
             checks=[q['checks']for q in blocks])
    check(row,i)
    a=[v for j in (0,1,3)for v in blocks[j]['active']]
    row['cert']=[packet['proof']['absolute'],max(v[0]for v in a),max(v[0]for v in ao['phase']),
                 max(v[4]for v in a),ph['scalar_max_error'],sum(v[8]for v in a),
                 sum(v[-1]for v in ao['phase']),max(v[11]for v in ao['phase'])]
    return row
