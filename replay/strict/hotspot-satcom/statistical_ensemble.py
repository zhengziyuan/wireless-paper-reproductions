"""Declared all-scheme feasible starts; unchanged complete original QT/RGD chains.

This is a numerical initialization policy, not an alternative optimizer. Every
declared start must execute and pass its original stopping/primal/bound gates.
Selecting a good completed start never repairs a failed or capped ensemble.
"""
import time
import hashlib
import numpy as np
from core import evaluate as instantaneous_evaluate,effective_rows
from statistical import (moments,evaluate,active_qt_update,feasible_initialization,
                         qt_loop,rate_value_gradient,expected_projector_square,
                         criterion_value_gradient)
from rgd_spectral_controls import phase_rgd
from termination import scheme_status,relative_stop

NAMES=('NoRIS','TwoStage','AO')
GATES=('physical_constraint_pass','convergence_pass','solver_primal_pass','qt_sdr_bound_pass')


def encode(array):
    array=np.asarray(array)
    return {'real':array.real.tolist(),'imag':array.imag.tolist()}


def decode(value):
    return np.asarray(value['real'])+1j*np.asarray(value['imag'])


def start_phases(phi0,seed,U):
    """Same declared phase schedule for TS/AO; NoRIS has no phase variable.

    start0 is the historical scenario draw. Starts1..U use an independent
    fixed-seed stream; seeds contain no observed rate or reference coordinate.
    """
    phases=[np.asarray(phi0).copy()]
    for start_id in range(1,U+1):
        # First13 hex digits are an exactly representable52-bit integer. This
        # language-independent schedule has an explicit MATLAB counterpart.
        uniform=[int(hashlib.sha256(f'{int(seed)}:3309957:{int(U)}:100000:{start_id}:{m}'.encode('ascii')).hexdigest()[:13],16)/2**52 for m in range(len(phi0))]
        phases.append(np.exp(2j*np.pi*np.asarray(uniform)))
    return phases


def feasible_start(Q,Psi,W0,noise,power,target,start_id):
    """Conservative start0 or exact same-QoS single-HU feasible start1..U.

    For fixed NHU beams, q_k/eta_k-I_k is the exact remaining interference
    allowance. Restoring power p in unit direction v adds p v^H Psi_k v.
    p=min(P-||W_NHU||_F^2, min_k allowance_k/(v^H Psi_k v)) therefore
    preserves all original constraints, with no changed QoS or evaluator.
    """
    U=len(Q);candidate=np.asarray(W0).copy();target=np.asarray(target)
    if not 0<=start_id<=U:raise ValueError('Start ID outside declared0..U ensemble')
    proof={'start_id':int(start_id),'selected_HU':None,'same_original_constraints':True}
    if start_id:
        user=start_id-1;direction=candidate[:,user];norm=np.linalg.norm(direction)
        if not norm>0:raise ValueError('Original conservative HU beam has zero direction')
        direction=direction/norm;candidate[:,:U]=0
        rp=np.real(np.einsum('nj,knm,mj->kj',np.conj(candidate),Psi,candidate))
        desired=np.diag(rp[:,U:]);den=np.sum(rp,axis=1)-desired+noise
        allowance=desired/target-den
        if np.min(allowance)<-1e-10:raise RuntimeError('Original fixed NHU beams are not feasible')
        coupling=np.real(np.einsum('n,knm,m->k',np.conj(direction),Psi,direction))
        if np.min(coupling)<-1e-10:raise RuntimeError('Original NHU moment is not PSD')
        available=max(0.,power-float(np.sum(abs(candidate)**2)))
        limits=np.divide(np.maximum(allowance,0),coupling,out=np.full_like(coupling,np.inf),where=coupling>0)
        allocated=min(available,float(np.min(limits)))
        candidate[:,user]=np.sqrt(allocated)*direction
        proof.update(selected_HU=int(user),HU_power=float(allocated),
                     NHU_slack_before_restoring_HU=allowance.tolist(),coupling=coupling.tolist())
    e=evaluate(Q,Psi,candidate,noise);proof['evaluation']=e
    proof['physical_feasibility_pass']=physical(e,U,power,target)
    if not proof['physical_feasibility_pass']:raise RuntimeError('Declared initialization violates original physical constraints')
    return candidate,proof


def physical(e,U,power,target):
    return bool(e['total_power']<=power*(1+1e-5) and np.min(np.asarray(e['sinr'])[U:]-target)>=-1e-5)


def _ao_checkpointed(config,f,phi,W0,proof,start_id,P,store,phase_due):
    """Replayable AO candidate; original update and stop expressions remain."""
    from twostage_phase_checkpoint import (PhaseCheckpointYield,PhaseStorageFailure,
        MAX_PHASE_BATCH_BYTES,MAX_SEGMENT_BYTES,MAX_INITIAL_BYTES)
    from failure_evidence import MAX_FAILURE_BYTES
    t=config['tuned_not_reported'];x=f['mean_inputs'];noise=f['noise'];power=f['power'];U=len(x['direct_mean'])
    target=np.full(len(x['nhu_mean']),10**(config['reported'].get('nhu_statistical_sinr_db',-3)/10))
    def retain_failure(stage,error,observed):
        try:path,receipt=store.save_failure(stage,error,observed)
        except Exception as evidence_error:
            raise PhaseStorageFailure('AO failure evidence could not be retained; lock preserved') from evidence_error
        raise PhaseStorageFailure('AO failure evidence retained at '+str(path)+
                                  '; complete_observation='+str(receipt['complete_observation'])) from error
    def write(fn,*args):
        try:return fn(*args)
        except Exception as error:retain_failure(fn.__name__,error,{'arguments':args})
    def yield_if_due(path,digest,phase,outer,inner):
        if ((phase_due is not None and phase_due()) or
                store.batch_budget['written']>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES-MAX_SEGMENT_BYTES-MAX_INITIAL_BYTES):
            try:store.release()
            except Exception as error:raise PhaseStorageFailure('AO writer-lock release failed') from error
            raise PhaseCheckpointYield('AO',start_id,inner,str(path),digest,store.context_sha256,
                                       phase=phase,outer_iteration=outer)
    if store.phase=='uninitialized':
        Q,Psi,_,_=moments(x,phi,False)
        value=evaluate(Q,Psi,W0,noise)['hu_sum_rate']
        path,digest=write(store.initialize,W0,proof,phi,value)
        yield_if_due(path,digest,'initial',0,0)
    while store.phase!='done':
        if store.phase=='before_qt':
            if phase_due is not None and phase_due():
                path=store.root/f'event-{store.seq:08d}.json'
                yield_if_due(path,store.previous_digest,store.last_kind,store.last_outer,0)
            Q,Psi,_,_=moments(x,store.phi,False)
            try:W,info=active_qt_update(Q,Psi,store.W,noise,power,target,t['solver'],t['solver_options'])
            except Exception as error:
                fixture=getattr(error,'fixture',None)
                if fixture is None:fixture={'Q':Q,'Psi':Psi,'W0':store.W,'noise':noise,'power':power,'target':target}
                retain_failure('active_qt_update',error,{'fixture':fixture,
                               'failure_receipt':getattr(error,'receipt',None)})
            record=dict(info['solver_diagnostics'],qt_bound_max_violation=info['qt_bound_max_violation'])
            path,digest=write(store.save_qt,W,record)
            yield_if_due(path,digest,'qt_accepted',store.outer,0)
        if store.phase=='inside_rgd':
            outer=store.outer;W=store.W;last_saved=[time.perf_counter()]
            def due(iteration):return time.perf_counter()-last_saved[0]>=60 or (phase_due is not None and phase_due())
            def save_iteration(state):
                path,digest=write(store.save_rgd,state);last_saved[0]=time.perf_counter()
                yield_if_due(path,digest,'rgd_accepted',outer,state['next_iteration'])
            try:
                finalphi,_,stop=phase_rgd(store.phi,lambda v:rate_value_gradient(x,v,W,noise),t,
                    resume_state=store.inner_state,iteration_hook=save_iteration,checkpoint_due=due,
                    checkpoint_context=store.inner_context())
            except Exception as error:
                retain_failure('phase_rgd',error,{'rgd_failure':getattr(error,'rgd_failure',None),
                               'AO_outer_iteration':outer,'W':W,
                               'last_persisted_sequence':store.seq,
                               'last_persisted_inner_iteration':None if store.inner_state is None else store.inner_state['next_iteration']})
            Q,Psi,_,_=moments(x,finalphi,False);value=evaluate(Q,Psi,W,noise)['hu_sum_rate']
            if value<store.history[-1]-1e-6:raise RuntimeError('Original exact statistical AO objective decreased')
            converged=(value-store.history[-1])/max(abs(store.history[-1]),1e-12)<t['relative_tolerance']
            path,digest=write(store.save_outer,value,stop,converged)
            yield_if_due(path,digest,'outer_accepted',outer,0)
    h=list(store.history);stops=list(store.stops);records=list(store.records)
    stops.append(relative_stop(h,t['ao_max_iterations'],t['relative_tolerance']))
    status=scheme_status(stops,records,t)
    W=store.W;finalphi=store.phi
    try:store.release()
    except Exception as error:raise PhaseStorageFailure('AO writer-lock release failed') from error
    return W,finalphi,h,status


def _qt_checkpointed(config,f,phi,W0,proof,start_id,Q,Psi,target,store,phase_due):
    """Candidate NoRIS QT: save every completed original solver iteration."""
    from twostage_phase_checkpoint import (PhaseCheckpointYield,PhaseStorageFailure,
        MAX_PHASE_BATCH_BYTES,MAX_SEGMENT_BYTES,MAX_INITIAL_BYTES)
    from failure_evidence import MAX_FAILURE_BYTES
    t=config['tuned_not_reported'];noise=f['noise'];power=f['power']
    def failure(stage,error,observed):
        try:path,receipt=store.save_failure(stage,error,observed)
        except Exception as cause:raise PhaseStorageFailure('QT failure evidence could not be retained; lock preserved') from cause
        raise PhaseStorageFailure('QT failure evidence retained at '+str(path)+
                                  '; complete_observation='+str(receipt['complete_observation'])) from error
    def write(fn,*args):
        try:return fn(*args)
        except Exception as error:failure(fn.__name__,error,{'arguments':args})
    def yield_if_due(path,digest,kind):
        if ((phase_due is not None and phase_due()) or
                store.batch_budget['written']>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES-MAX_SEGMENT_BYTES-MAX_INITIAL_BYTES):
            try:store.release()
            except Exception as error:raise PhaseStorageFailure('QT writer-lock release failed') from error
            raise PhaseCheckpointYield(store.context['scheme'],start_id,len(store.records),str(path),digest,store.context_sha256,phase=kind)
    if store.seq==0:
        try:initial=evaluate(Q,Psi,W0,noise)['hu_sum_rate']
        except Exception as error:failure('initial_qt_evaluate',error,{'W0':W0,'proof':proof,'phi':phi})
        path,digest=write(store.initialize,W0,proof,phi,initial)
        yield_if_due(path,digest,'initial')
    while not store.done:
        if phase_due is not None and phase_due():
            yield_if_due(store.root/f'event-{store.seq:08d}.json',store.previous_digest,
                         'initial' if store.seq==1 else 'qt_accepted')
        try:candidate,info=active_qt_update(Q,Psi,store.W,noise,power,target,t['solver'],t['solver_options'])
        except Exception as error:
            fixture=getattr(error,'fixture',None)
            if fixture is None:fixture={'Q':Q,'Psi':Psi,'W0':store.W,'noise':noise,'power':power,'target':target}
            failure('active_qt_update',error,{'fixture':fixture,'failure_receipt':getattr(error,'receipt',None)})
        try:
            value=info['after']['hu_sum_rate']
            record=dict(info['solver_diagnostics'],qt_bound_max_violation=info['qt_bound_max_violation'])
            if value<store.history[-1]-1e-6:raise RuntimeError('Corrected statistical QT exact objective decreased')
            stop=(value-store.history[-1])/max(abs(store.history[-1]),1e-12)<t['relative_tolerance']
        except Exception as error:
            failure('qt_completed_candidate_validation',error,{'candidate':candidate,'info':info,'previous':store.history[-1]})
        path,digest=write(store.save_qt,candidate,value,record,stop)
        yield_if_due(path,digest,'qt_accepted')
    W=store.W;history=list(store.history);records=list(store.records)
    stop=relative_stop(history,t['qt_max_iterations'],t['relative_tolerance'])
    try:store.release()
    except Exception as error:raise PhaseStorageFailure('QT writer-lock release failed') from error
    return W,history,stop,records


def execute_start(name,config,f,phi,start_id,P,*,phase_store_factory=None,phase_due=None,ao_store_factory=None,qt_store_factory=None,geometry_gate=None):
    """Each scheme runs its entire source algorithm, including all inner stops."""
    start=time.perf_counter();t=config['tuned_not_reported'];x=f['mean_inputs'];noise,power=f['noise'],f['power'];U=len(x['direct_mean'])
    target=np.full(len(x['nhu_mean']),10**(config['reported'].get('nhu_statistical_sinr_db',-3)/10))
    no_ris=name=='NoRIS';Q,Psi,mu,_=moments(x,phi,no_ris)
    store=None;retained=None;ao_store=None;qt_store=None
    if name=='NoRIS' and qt_store_factory is not None:
        from twostage_phase_checkpoint import PhaseStorageFailure
        try:
            qt_store=qt_store_factory(start_id,phi,P);qt_store.acquire()
            if qt_store.load():retained={'W0':qt_store.W0,'proof':qt_store.proof}
        except Exception as error:raise PhaseStorageFailure('QT checkpoint preflight failed') from error
    if name=='TwoStage' and phase_store_factory is not None:
        from twostage_phase_checkpoint import PhaseStorageFailure
        try:
            store=phase_store_factory(start_id,phi,P)
            store.acquire();retained=store.load()
        except Exception as error:raise PhaseStorageFailure('phase checkpoint preflight failed') from error
    if name=='AO' and ao_store_factory is not None:
        from twostage_phase_checkpoint import PhaseStorageFailure
        try:
            ao_store=ao_store_factory(start_id,phi,P)
            ao_store.acquire()
            if ao_store.load():retained={'W0':ao_store.W0,'proof':ao_store.proof}
        except Exception as error:raise PhaseStorageFailure('AO checkpoint preflight failed') from error
    if retained is None and (store is not None or ao_store is not None or qt_store is not None) and phase_due is not None and phase_due():
        from twostage_phase_checkpoint import PhaseDeadlineBeforeInitialization,PhaseStorageFailure
        active_store=store if store is not None else (ao_store if ao_store is not None else qt_store)
        try:active_store.release()
        except Exception as error:raise PhaseStorageFailure('deadline writer-lock release failed') from error
        raise PhaseDeadlineBeforeInitialization(name,start_id)
    if retained is None:
        if geometry_gate is not None:
            from twostage_phase_checkpoint import PhaseStorageFailure
            try:geometry_gate.check_start(start_id,phi,P)
            except Exception as error:raise PhaseStorageFailure('authorized geometry changed before initialization') from error
        W0=feasible_initialization(Q,Psi,mu,x['nhu_mean'],noise,power,target,t['initialization_solver'],t['solver_options'])
        W0,proof=feasible_start(Q,Psi,W0,noise,power,target,start_id)
        if store is not None:
            try:store.initialize(W0,proof)
            except Exception as error:raise PhaseStorageFailure('phase initialization checkpoint failed') from error
    else:
        W0=retained['W0'];proof=retained['proof']
    if name=='NoRIS':
        if qt_store is None:W,h,stop,records=qt_loop(Q,Psi,W0,noise,power,target,t)
        else:W,h,stop,records=_qt_checkpointed(config,f,phi,W0,proof,start_id,Q,Psi,target,qt_store,phase_due)
        status=scheme_status([stop],records,t);finalphi=phi
    elif name=='TwoStage':
        if store is None:
            finalphi,hp,sp=phase_rgd(phi,lambda v:criterion_value_gradient(x,v,P),t)
        else:
            from twostage_phase_checkpoint import PhaseCheckpointYield,MAX_PHASE_BATCH_BYTES,MAX_SEGMENT_BYTES,MAX_INITIAL_BYTES
            from failure_evidence import MAX_FAILURE_BYTES
            last_saved=[time.perf_counter()]
            def due(iteration):
                return time.perf_counter()-last_saved[0]>=60 or (phase_due is not None and phase_due())
            def save_iteration(state):
                try:checkpoint_path,checkpoint_sha256=store.save(state)
                except Exception as error:raise PhaseStorageFailure('phase iteration checkpoint failed') from error
                last_saved[0]=time.perf_counter()
                if ((phase_due is not None and phase_due()) or
                        store.batch_budget['written']>MAX_PHASE_BATCH_BYTES-MAX_FAILURE_BYTES-MAX_SEGMENT_BYTES-MAX_INITIAL_BYTES):
                    raise PhaseCheckpointYield(name,start_id,state['next_iteration'],str(checkpoint_path),
                                               checkpoint_sha256,store.checkpoint_context)
            try:
                finalphi,hp,sp=phase_rgd(phi,lambda v:criterion_value_gradient(x,v,P),t,
                    resume_state=None if retained is None else retained['resume_state'],
                    iteration_hook=save_iteration,checkpoint_due=due,checkpoint_context=store.checkpoint_context)
            except PhaseCheckpointYield:
                try:store.release()
                except Exception as error:raise PhaseStorageFailure('phase writer-lock release failed') from error
                raise
            try:store.finish(sp)
            except Exception as error:raise PhaseStorageFailure('phase finish checkpoint failed') from error
            if phase_due is not None and phase_due():
                checkpoint_path=store.root/f'phase-{store.seq:06d}.json'
                checkpoint_sha256=store.previous_digest
                try:store.release()
                except Exception as error:raise PhaseStorageFailure('phase writer-lock release failed') from error
                raise PhaseCheckpointYield(name,start_id,sp['iterations'],str(checkpoint_path),
                                           checkpoint_sha256,store.checkpoint_context)
            try:store.release()
            except Exception as error:raise PhaseStorageFailure('phase writer-lock release failed') from error
        Q,_,_,_=moments(x,finalphi)
        if qt_store_factory is None:W,hr,sr,records=qt_loop(Q,Psi,W0,noise,power,target,t)
        else:
            if store is None:raise PhaseStorageFailure('TwoStage QT recovery requires a persisted finished phase')
            from qt_checkpoint import parent_phase_identity
            try:
                parent=parent_phase_identity(store.root/'finished.json')
                qt_store=qt_store_factory(start_id,finalphi,P,scheme='TwoStage',parent_phase=parent)
                qt_store.acquire();existing=qt_store.load()
                if existing and (qt_store.W0.dtype!=W0.dtype or qt_store.W0.tobytes()!=W0.tobytes() or
                                 qt_store.phi.dtype!=np.asarray(finalphi).dtype or
                                 qt_store.phi.tobytes()!=np.asarray(finalphi).tobytes() or qt_store.proof!=proof):
                    raise ValueError('TwoStage QT parent initialization differs from completed phase')
            except Exception as error:raise PhaseStorageFailure('TwoStage QT checkpoint preflight failed') from error
            W,hr,sr,records=_qt_checkpointed(config,f,finalphi,W0,proof,start_id,Q,Psi,target,qt_store,phase_due)
        h={'phase':hp,'QT':hr};status=scheme_status([sp,sr],records,t)
    elif name=='AO':
        if ao_store is not None:
            W,finalphi,h,status=_ao_checkpointed(config,f,phi,W0,proof,start_id,P,ao_store,phase_due)
            Q,Psi,_,_=moments(x,finalphi,False)
        else:
            finalphi=np.asarray(phi).copy();W=W0.copy();h=[evaluate(Q,Psi,W,noise)['hu_sum_rate']];stops=[];records=[]
            for iteration in range(t['ao_max_iterations']):
                Q,_,_,_=moments(x,finalphi)
                W,info=active_qt_update(Q,Psi,W,noise,power,target,t['solver'],t['solver_options'])
                records.append(dict(info['solver_diagnostics'],qt_bound_max_violation=info['qt_bound_max_violation']))
                finalphi,_,stop=phase_rgd(finalphi,lambda v:rate_value_gradient(x,v,W,noise),t);stops.append(stop)
                Q,_,_,_=moments(x,finalphi);value=evaluate(Q,Psi,W,noise)['hu_sum_rate']
                if value<h[-1]-1e-6:raise RuntimeError('Original exact statistical AO objective decreased')
                h.append(value)
                if (h[-1]-h[-2])/max(abs(h[-2]),1e-12)<t['relative_tolerance']:break
            stops.append(relative_stop(h,t['ao_max_iterations'],t['relative_tolerance']))
            status=scheme_status(stops,records,t)
    else:raise ValueError(name)
    e=evaluate(Q,Psi,W,noise)
    checks={'physical_constraint_pass':physical(e,U,power,target),
            'convergence_pass':bool(status['converged']),
            'solver_primal_pass':bool(status['numerical']['solver_primal_pass']),
            'qt_sdr_bound_pass':bool(status['numerical']['qt_sdr_bound_pass'])}
    return {'start_id':int(start_id),'scheme':name,'executed':True,'status':status,
            'checks':checks,'evaluation':e,'history':h,'initial_feasibility_proof':proof,
            'initial_state':{'phi':encode(phi),'W':encode(W0)},
            'final_state':{'phi':encode(finalphi),'W':encode(W),'no_ris':no_ris},
            'elapsed_seconds':time.perf_counter()-start}


def summarize_starts(records,required_ids):
    """All starts gate certification; best completed trajectory chooses design."""
    required_ids=list(required_ids);actual=[r['start_id'] for r in records]
    all_executed=len(actual)==len(required_ids) and sorted(actual)==sorted(required_ids) and all(r.get('executed') is True for r in records)
    checks={k:bool(all_executed and all(r.get('checks',{}).get(k) is True for r in records)) for k in GATES}
    accepted=[r for r in records if r.get('executed') is True and all(r.get('checks',{}).get(k) is True for k in GATES)]
    selected=None if not accepted else max(accepted,key=lambda r:(r['evaluation']['hu_sum_rate'],-r['start_id']))
    return {'required_start_ids':required_ids,'executed_start_ids':actual,'all_required_starts_executed':all_executed,
            'all_required_starts_pass':all(checks.values()),'checks':checks,
            'selected_start_id':None if selected is None else selected['start_id'],
            'selection_rule':'maximum original source approximate sum-rate among completed physically feasible trajectories; lowest start ID breaks exact ties',
            'selection_does_not_certify_failed_or_capped_ensemble':True},selected


def designs(config,f,load_start=None,save_start=None,emit=None,*,load_mc=None,save_mc=None,
            phase_store_factory=None,phase_due=None,ao_store_factory=None,save_failure=None,qt_store_factory=None,geometry_gate=None):
    x=f['mean_inputs'];U=len(x['direct_mean']);t=config['tuned_not_reported'];begin=time.perf_counter()
    if geometry_gate is None:phases=start_phases(f['phi0'],t['seed'],U);P=expected_projector_square(x)
    else:
        from twostage_phase_checkpoint import PhaseStorageFailure
        try:geometry_gate.check()
        except Exception as error:raise PhaseStorageFailure('authorized geometry changed before designs') from error
        phases=geometry_gate.phases;P=geometry_gate.P
    outputs={};states={}
    for name in NAMES:
        records=[]
        for start_id,phi in enumerate(phases):
            if geometry_gate is not None:
                try:geometry_gate.check_start(start_id,phi)
                except Exception as error:raise PhaseStorageFailure('authorized geometry changed before start') from error
            record=None if load_start is None else load_start(name,start_id)
            if record is None:
                try:record=execute_start(name,config,f,phi,start_id,P,
                                         phase_store_factory=phase_store_factory,phase_due=phase_due,
                                         ao_store_factory=ao_store_factory,qt_store_factory=qt_store_factory,geometry_gate=geometry_gate)
                except Exception as error:
                    fixture=getattr(error,'fixture',None);rgd_failure=getattr(error,'rgd_failure',None)
                    if (fixture is not None or rgd_failure is not None) and save_failure is not None:
                        save_failure(name,start_id,error,{'fixture':fixture,'rgd_failure':rgd_failure,
                                                        'failure_receipt':getattr(error,'receipt',None)})
                        from twostage_phase_checkpoint import PhaseStorageFailure
                        raise PhaseStorageFailure('solver failure evidence retained; scientific continuation stopped') from error
                    if fixture is not None or rgd_failure is not None:
                        from failure_evidence import failure_value
                    if fixture is not None:fixture,omissions=failure_value(fixture)
                    else:omissions=[]
                    rgd_observation=None
                    if rgd_failure is not None:
                        rgd_observation,rgd_omissions=failure_value(rgd_failure)
                        omissions+=rgd_omissions
                    record={'start_id':start_id,'scheme':name,'executed':True,'exception':str(error),
                            'exception_type':type(error).__name__,'failure_receipt':getattr(error,'receipt',None),
                            'failure_fixture':fixture,'failure_fixture_omissions':omissions,
                            'rgd_failure':rgd_observation,
                            'checks':{k:False for k in GATES}}
                if save_start is not None:save_start(name,start_id,record)
            records.append(record)
            if emit is not None:emit({'scheme':name,'start_id':start_id,'checks':record['checks'],
                                     'elapsed_seconds':time.perf_counter()-begin})
        ensemble,selected=summarize_starts(records,range(U+1))
        if selected is None:
            outputs[name]={'ensemble':ensemble,'all_start_records':records,'status':{'converged':False,'algorithm_success':False,
                'numerical':{'solver_primal_pass':ensemble['checks']['solver_primal_pass'],'qt_sdr_bound_pass':ensemble['checks']['qt_sdr_bound_pass']}}}
            continue
        selected_status=selected['status'];maximum_primal=max(r.get('status',{}).get('numerical',{}).get('maximum_primal_relative_violation',0) or 0 for r in records)
        maximum_bound=max(r.get('status',{}).get('numerical',{}).get('maximum_qt_sdr_bound_violation',0) or 0 for r in records)
        outputs[name]={'evaluation':selected['evaluation'],'history':selected['history'],
            'selected_actual_status':selected_status,'ensemble':ensemble,'all_start_records':records,
            'status':{'converged':ensemble['checks']['convergence_pass'],'algorithm_success':ensemble['all_required_starts_pass'],
                'termination':'all_declared_starts_reached_all_original_stop_rules' if ensemble['checks']['convergence_pass'] else 'one_or_more_declared_starts_failed_or_capped',
                'blocks_by_start':[{ 'start_id':r['start_id'],'actual_blocks':r.get('status',{}).get('blocks',[])} for r in records],
                'numerical':{'solver_primal_pass':ensemble['checks']['solver_primal_pass'],
                    'qt_sdr_bound_pass':ensemble['checks']['qt_sdr_bound_pass'],
                    'maximum_primal_relative_violation':maximum_primal,'maximum_qt_sdr_bound_violation':maximum_bound,
                    'solver_primal_relative_tolerance':t.get('solver_primal_relative_tolerance',1e-5),'qt_bound_tolerance':t.get('qt_bound_tolerance',1e-5)}}}
        state=selected['final_state'];states[name]=(decode(state['phi']),decode(state['W']),state['no_ris'])
    # Same fresh channel draws across all selected fixed statistical designs.
    from scenario_geometry import sample_scenario
    from paired_mc_resume import paired_draws
    if geometry_gate is not None:
        try:geometry_gate.check()
        except Exception as error:raise PhaseStorageFailure('authorized geometry changed before Monte Carlo') from error
    saved_mc=None if load_mc is None else load_mc()
    samples,rp=paired_draws(config,U,f['noise'],states,sample_scenario,effective_rows,instantaneous_evaluate,
                            resume_state=saved_mc,checkpoint_hook=save_mc)
    for name in states:
        array=np.asarray(samples[name]);received=rp[name]/len(array);desired=np.diag(received)
        sinr=desired/(np.sum(received,axis=1)-desired+f['noise'])
        outputs[name]['independent_MC']={'count':len(array),'exact_ergodic_sum_rate_estimate':float(np.mean(array)),
            'standard_error':float(np.std(array,ddof=1)/np.sqrt(len(array))),
            'ratio_of_empirical_expected_powers_sum_rate':float(np.sum(np.log2(1+sinr[:U]))),
            'ratio_of_expected_powers_source_approximation_is_not_exact_E_log':True,'hu_rate_samples':array.tolist()}
    return {'schemes':outputs,'checks':{k:all(v['ensemble']['checks'][k] for v in outputs.values()) for k in GATES},
            'model':'full_finite_Rician_original_ratio_of_expected_powers','algorithm':'corrected_QT_erratum',
            'phase_method':'original_RGD_direction_retraction_Armijo_and_threshold_with_declared_unreported_positive_step_controls',
            'initialization_policy':config['initialization_ensemble'],'elapsed_seconds':time.perf_counter()-begin,
            'declared_HU_pair_distance_contract_pass':True,'all_original_source_constraints_verified':False,
            'historical_author_coordinates_recovered':False,'reference_ordinates_used':False}
