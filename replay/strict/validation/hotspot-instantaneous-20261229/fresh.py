"""One independent chapter sample with 25 phase variables and 16 beams."""
import time
import numpy as np
from active import solve as active
from phase_matrix import optimize
from instant import need,physical,terminal,close,numerical,REL
from rebuild import scene,stream,evaluate,decode,c2,norm
from lifted import affine,randomized
from check_lift import lifted,expressions
from repair import certified
from sdp_factor import factor
from benchmarks import initial
from continuation import terminal_state
import core


def observe(h,n,W):
    """Independent received powers with the diagonal explicitly removed."""
    R=np.vstack((h,n))@W
    desired=np.diag(R).copy()
    np.fill_diagonal(R,0.)
    I=1+(abs(R)**2).sum(axis=1)
    s=abs(desired)**2/I
    r=float(np.log1p(s[:6]).sum()/np.log(2.))
    p=float(np.vdot(W,W).real)
    record=[p,r,*s.tolist()]
    need(physical(record),'physical power and SINRs')
    return record


def active_step(h,n,W,target,warm):
    a=core.qt_parameters(h,W,1.)
    new,prices,r=active(h,n,W,a,target,warm)
    obs=observe(h,n,new)
    close(obs[1],r['rate'],'active rate')
    close(obs[0],r['power'],'active power')
    R=h@new
    desired=np.diag(R).copy()
    np.fill_diagonal(R,0.)
    d=1+2*(a.conj()*desired).real-abs(a)**2*(1+(abs(R)**2).sum(axis=1))
    need(d.min()>0,'active log domain')
    close(float(np.log2(d).sum()),r['objective'],'active objective')
    info=[r[k]for k in ('gap','physical_violation','qt_violation','stationarity','minimum_protected_margin',
                       'objective','rate','iterations')]+[len(r['failed_trials'])]
    return new,prices,info


def phase_step(f,w,x,z):
    d,c=(f[k]for k in ('direct','cascade'))
    a=core.qt_parameters(core.effective_rows(d,c,x),w,1.)
    args=d,c,w,a,1.
    try:
        V,r=factor(*affine(*args),x)
    except (ValueError,ArithmeticError,np.linalg.LinAlgError):
        V,r=certified(*affine(*args),x)
        r['secondary_search']=True
    selected=randomized(V,z,*args,x,r)
    objective,D=lifted(f,w,a,V)
    close(objective,r['objective'],'lifted score')
    S=np.diag(r['dual'])-D
    dmin=np.linalg.eigvalsh(S)[0]
    gap=float(np.trace(S@V).real)
    need(norm(np.diag(V)-1)<1e-11 and np.linalg.eigvalsh(V).min()>=-1e-11,'primal PSD')
    need(dmin>=-1.e-12 and -1.e-11<=gap<=1.e-7,'full-cone gap')
    close(gap,r['gap'],'dual gap')
    ev,U=np.linalg.eigh(V)
    Y=(U*np.sqrt(np.maximum(ev,0)))@U.conj().T@z
    q=np.conj(Y[:-1]/Y[-1])
    candidates=np.vstack((x,(q/abs(q)).T,selected))
    values=expressions(f,w,a,candidates)
    need(values[:-1].max()<=values[-1]+1e-8 and values[-1]<=r['upper']+1e-8,'projection selection')
    close(values[-1],r['rounded'],'rounded score')
    need(r['candidates']==1000 and norm(candidates[r['selected']]-selected)<1.e-9,'1000 candidates')
    obs=terminal_state(f,selected,w)['observation']
    need(obs[1]>=r['rounded']-1e-8,'lifted lower bound')
    info=[r[k]for k in ('gap','diag_error','eigen_min','dual_min','root_error','unit_modulus','objective',
                       'rounded','incumbent','selected','outside_log_domain','rank_columns')]
    info.append(int(r.get('secondary_search',False)))
    return selected,obs,info


def stopping(values,grad=0.,steps=0):
    dv=np.diff(values)
    fractions=dv/np.maximum(np.abs(values[:-1]),1e-12)
    out=[len(dv),float(fractions[-1]),float(min(fractions[:-1],default=REL)),float(dv.min()),grad,steps]
    terminal(out)
    return out


def combine(actions,phases=()):
    p=max(x[1]for x in actions)
    q=max(x[2]for x in actions)
    if phases:
        need(len(phases)==len(actions),'two blocks')
        p=max(p,max(max(x[1],-x[2]) for x in phases))
        q=max(q,max(x[7]-x[6]for x in phases))
    checks=[p,q,0,len(actions)+len(phases)]
    need(all(numerical(checks)),'power and minorant tests')
    return checks


def beam_only(h,n,target,w):
    seq=[observe(h,n,w)[1]]
    warm=None
    active_rows=[]
    for j in range(200):
        w,warm,record=active_step(h,n,w,target,warm)
        obs=observe(h,n,w)
        active_rows.append(record)
        seq.append(obs[1])
        if (seq[-1]-seq[-2])/max(abs(seq[-2]),1e-12)<REL:
            break
    return dict(observation=obs,w=c2(w),history=seq,active=active_rows,
                checks=combine(active_rows),stops=stopping(seq))


def ao(f,rng,w,packet):
    d,c,n,x=(f[k]for k in ('direct','cascade','nhu','phi0'))
    target=f['nhu_target']
    h=core.effective_rows(d,c,x)
    seq=[observe(h,n,w)[1]]
    active_rows=[];phases=[];warm=None
    halted=False
    records={}
    phase_time=0.
    prev=packet.get('cursor')
    if prev:
        w=decode(prev['w'])
        x=decode(prev['phi'])
        seq=prev['seq']
        phases=prev['phase']
        warm=np.asarray(prev['warm']) if prev['warm'] is not None else None
        active_rows=prev['active']
        records=prev['records']
        phase_time=prev['phase_time']
        h=core.effective_rows(d,c,x)
        close(observe(h,n,w)[1],seq[-1],'last complete iterate')
        need(len(seq)==1+len(active_rows)==1+len(phases),'prior AO order')
    cursor=len(seq)
    packet['cursor']=dict(w=c2(w),phi=c2(x),seq=seq,active=active_rows,phase=phases,
                  phase_time=phase_time,warm=None if warm is None else warm.tolist(),records=records)
    if prev and 'pending_phase' in prev:
        packet['cursor']['pending_phase']=prev['pending_phase']
    # Consume all 200 randomization blocks just as in the original generator.
    for j,z in enumerate(stream(rng),1):
        if halted or j<cursor:
            continue
        if 'pending_phase' in packet['cursor']:
            saved=packet['cursor']['pending_phase']
            need(saved['step']==j,'phase continuation')
            w,warm,record=decode(saved['w']),np.asarray(saved['warm']),saved['record']
        else:
            w,warm,record=active_step(h,n,w,target,warm)
            packet['cursor']['pending_phase']=dict(step=j,w=c2(w),warm=warm.tolist(),record=record)
        start=time.monotonic()
        x,obs,proof=phase_step(f,w,x,z)
        phase_time+=time.monotonic()-start
        close(proof[8],record[6],'tight QT value')
        h=core.effective_rows(d,c,x)
        active_rows.append(record);phases.append(proof)
        seq.append(obs[1])
        if j in (20,100):
            records[str(j)]=dict(observation=obs,w=c2(w),phi=c2(x))
        packet['cursor'].update(w=c2(w),phi=c2(x),warm=warm.tolist(),phase_time=phase_time)
        del packet['cursor']['pending_phase']
        halted=(seq[-1]-seq[-2])/max(abs(seq[-2]),1e-12)<REL
    need(j==200,'original randomization count')
    for budget in (20,100):
        if budget>=len(seq)-1:
            records[str(budget)]=None
    return dict(observation=obs,w=c2(w),phi=c2(x),history=seq,active=active_rows,phase=phases,
          checks=combine(active_rows,phases),stops=stopping(seq),endpoints=records,phase_time=phase_time)


def sample(cfg,i,previous,packet):
    t=cfg['tuned_not_reported']
    need(t['ao_max_iterations']==t['qt_max_iterations']==200 and t['rgd_max_iterations']==5000,'caps')
    need(t['gradient_tolerance']==1.e-6 and t['relative_tolerance']==REL and t['randomization_count']==1000,'budgets')
    need(t['monte_carlo_realizations']==1000 and t['initial_hu_sinr']==.001,'scene')
    f,rng=scene(cfg,previous)
    d,c,n,x=(f[k]for k in ('direct','cascade','nhu','phi0'))
    need(d.shape==(6,16) and c.shape==(6,25,16) and n.shape==(10,16),'geometry')
    h=core.effective_rows(d,c,x)
    target=f['nhu_target']
    w0=decode(packet['initial']) if 'initial' in packet else initial(f,h)
    initial_obs=observe(h,n,w0)
    need(min(initial_obs[2:8])>=.001-1.e-5,'initial HU requirements')
    packet.update(index=i,initial=c2(w0))
    t0=time.monotonic()
    if 'AO' not in packet:
        packet['AO']=ao(f,rng,w0,packet)
        del packet['cursor']
        packet['after']=rng.bit_generator.state
    t1=time.monotonic()
    phase=packet['phase'] if 'phase' in packet else optimize(f)
    t2=time.monotonic()
    u=decode(phase['phi'])
    packet['phase']=phase
    b=packet.get('TwoStage')
    if b is None:
        b=beam_only(core.effective_rows(d,c,u),n,target,w0)
    b['stops'][4:]=[phase['residual'],len(phase['trace'])-1]
    terminal(b['stops'])
    packet['TwoStage']=b
    t3=time.monotonic()
    w=decode(packet['direct_initial']) if 'direct_initial' in packet else initial(f,d)
    packet['direct_initial']=c2(w)
    if 'NoRIS' not in packet:
        packet['NoRIS']=beam_only(d,n,target,w)
    t4=time.monotonic()
    if 'RandRIS' not in packet:
        packet['RandRIS']=beam_only(h,n,target,w0)
    t5=time.monotonic()
    packet['elapsed']=[t4-t3,t5-t4,t3-t1,t2-t1,t1-t0,packet['AO']['phase_time']]
    packet['passes']=[terminal(packet[k]['stops'])for k in ('AO','TwoStage','NoRIS','RandRIS')]
    return packet

