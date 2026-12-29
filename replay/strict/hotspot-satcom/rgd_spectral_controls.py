"""Same original RGD with alternating positive spectral step seeds.

BB1/BB2 choose only step size before the unchanged original Armijo check.
No direction, stopping threshold, cap, constraint or model is changed.
"""
import numpy as np
from termination import gradient_stop
from rgd_numerical_controls import criterion_increment,rate_increment


def _restore_iteration_state(state, phi, settings, checkpoint_context):
    """Restore one accepted-iteration state; caller must bind all inputs.

    The caller is responsible for persisting the snapshot and for making
    ``checkpoint_context`` identify the actual objective closure, source,
    geometry, runtime and enclosing algorithm state. This function does not
    authenticate that context, provide durable storage, or admit a real run.
    """
    if not isinstance(state, dict) or not isinstance(checkpoint_context, str) or not checkpoint_context:
        raise ValueError('a nonempty caller-bound checkpoint context is required')
    if state.get('schema') != 'spectral-rgd-accepted-iteration-v1' or state.get('context') != checkpoint_context:
        raise ValueError('RGD checkpoint context or schema mismatch')
    cap = settings['rgd_max_iterations']; tolerance = settings['gradient_tolerance']
    if state.get('iteration_cap') != cap or state.get('gradient_tolerance') != tolerance:
        raise ValueError('RGD checkpoint stopping settings differ')
    iteration = state.get('next_iteration'); backtracks = state.get('backtracks')
    if type(iteration) is not int or not 0 <= iteration <= cap or type(backtracks) is not int or backtracks < 0:
        raise ValueError('invalid accepted-iteration count')
    history = state.get('history')
    if not isinstance(history, list) or len(history) != iteration + 1:
        raise ValueError('incomplete accepted objective history')
    if any(type(v) not in (int, float) or not np.isfinite(v) for v in history):
        raise ValueError('invalid accepted objective history')
    value = state.get('value'); seed = state.get('seed')
    if (type(value) not in (int, float) or not np.isfinite(value) or value != history[-1] or
            type(seed) not in (int, float) or not np.isfinite(seed) or seed <= 0):
        raise ValueError('invalid accepted objective or step seed')
    restored_phi = state.get('phi'); restored_g = state.get('gradient')
    if (not isinstance(restored_phi, np.ndarray) or not isinstance(restored_g, np.ndarray) or
            restored_phi.dtype.kind not in 'fc' or restored_g.dtype.kind not in 'fc' or
            restored_phi.shape != np.asarray(phi).shape or restored_g.shape != restored_phi.shape or
            not np.all(np.isfinite(restored_phi)) or not np.all(np.isfinite(restored_g))):
        raise ValueError('invalid accepted phase or gradient')
    return (restored_phi.copy(), float(value), restored_g.copy(), list(history),
            float(seed), backtracks, iteration)


def _phase_stop(g,history,settings,backtracks):
    stop=gradient_stop(np.linalg.norm(g),len(history)-1,settings['rgd_max_iterations'],settings['gradient_tolerance'])
    stop.update(numerical_controls='original_RGD_direction_retraction_Armijo_with_alternating_BB1_BB2_positive_step_seeds_and_exact_polynomial_increment',
                total_backtracks=backtracks,gradient_threshold_unchanged=True)
    return stop


def phase_rgd(phi,fg,settings,*,resume_state=None,iteration_hook=None,checkpoint_context=None,
              checkpoint_due=None):
    # These are the existing declared source evaluator closures, not guessed
    # channels. Reject unknown evaluators instead of silently changing them.
    closure=dict(zip(fg.__code__.co_freevars,(c.cell_contents for c in fg.__closure__ or ())))
    if 'P' in closure:
        increment=lambda old,new:criterion_increment(closure['x'],old,new,closure['P'])
    elif 'W' in closure and 'noise' in closure:
        increment=lambda old,new:rate_increment(closure['x'],old,new,closure['W'],closure['noise'])
    else:raise ValueError('No exact original objective-increment contract for this evaluator')
    if (resume_state is not None or iteration_hook is not None) and (not isinstance(checkpoint_context,str) or not checkpoint_context):
        raise ValueError('a nonempty caller-bound checkpoint context is required')
    try:
        if resume_state is None:
            phi=np.asarray(phi).copy();value,g=fg(phi);history=[value];seed=1/max(np.linalg.norm(g),np.finfo(float).tiny);backtracks=0;first_iteration=0
        else:
            phi,value,g,history,seed,backtracks,first_iteration=_restore_iteration_state(resume_state,phi,settings,checkpoint_context)
        last_emitted=first_iteration if resume_state is not None else -1
        def emit_checkpoint(count):
            nonlocal last_emitted
            iteration_hook({'schema':'spectral-rgd-accepted-iteration-v1','context':checkpoint_context,
                            'iteration_cap':settings['rgd_max_iterations'],
                            'gradient_tolerance':settings['gradient_tolerance'],
                            'next_iteration':count,'backtracks':backtracks,
                            'phi':phi.copy(),'gradient':np.asarray(g).copy(),
                            'history':[float(v) for v in history],
                            'value':float(value),'seed':float(seed)})
            last_emitted=count
        for iteration in range(first_iteration,settings['rgd_max_iterations']):
            trialphi=None;delta=None;alpha=None;trial_alpha=None;search=None;seed_at_iteration_start=seed
            norm2=float(np.vdot(g,g).real)
            if np.sqrt(norm2)<=settings['gradient_tolerance']:break
            alpha=seed
            for search in range(60):
                trial_alpha=alpha
                trialphi=phi+alpha*g;trialphi/=abs(trialphi);delta=increment(phi,trialphi)
                if delta>=1e-4*alpha*norm2:break
                alpha/=2;backtracks+=1
            else:raise RuntimeError('Original RGD stable exact-increment Armijo exhausted; no stop or gate relaxed')
            trial,trialg=fg(trialphi)
            step=np.angle(np.conj(phi)*trialphi);old_theta=np.real(np.conj(1j*phi)*g);new_theta=np.real(np.conj(1j*trialphi)*trialg)
            curvature=float(step@(old_theta-new_theta));distance=float(step@step)
            if curvature>0 and distance>0:
                bb1=distance/curvature;yy=float((old_theta-new_theta)@(old_theta-new_theta));bb2=curvature/yy
                seed=bb2 if iteration%2==0 else bb1
            else:seed=2*alpha
            seed=float(np.clip(seed,1e-12,1e12))
            phi,value,g=trialphi,trial,trialg;history.append(value)
            if iteration_hook is not None and (checkpoint_due is None or checkpoint_due(iteration+1)):
                emit_checkpoint(iteration+1)
        if iteration_hook is not None and last_emitted != len(history)-1:
            emit_checkpoint(len(history)-1)
        return phi,history,_phase_stop(g,history,settings,backtracks)
    except Exception as error:
        state=locals();observed_history=state.get('history')
        if not isinstance(observed_history,list):observed_history=[]
        if all(type(v) in (float,np.float64) for v in observed_history):
            observed_history=np.asarray(observed_history,dtype=np.float64)
        error.rgd_failure={'schema':'spectral-rgd-failure-observation-v1','context':checkpoint_context,
            'phi':state.get('phi'),'gradient':state.get('g'),'value':state.get('value'),
            'seed':state.get('seed'),'backtracks':state.get('backtracks'),'iteration':state.get('iteration'),
            'seed_at_iteration_start':state.get('seed_at_iteration_start'),
            'search':state.get('search'),'alpha':state.get('alpha'),'trial_alpha':state.get('trial_alpha'),'trial_phi':state.get('trialphi'),
            'delta':state.get('delta'),'norm_squared':state.get('norm2'),
            'history_count':len(observed_history),'history':observed_history,
            'resume_iteration':state.get('first_iteration'),'iteration_cap':settings.get('rgd_max_iterations'),
            'gradient_tolerance':settings.get('gradient_tolerance')}
        raise
