"""Paired channel sampling with optional accepted-draw checkpoints.

The scientific sampling, order of schemes, budget and accumulations are the
same as the existing statistical runner. Persistence and source/configuration
binding remain the responsibility of the caller; this module never writes.
"""
import copy
import math

import numpy as np


def _complex_array(array):
    value = np.asarray(array)
    if value.dtype.kind not in 'fc' or not np.all(np.isfinite(value)):
        raise ValueError('selected design must have finite floating-point values')
    # Store the exact selected input representation, including signed zero.
    # Numeric list equality alone would treat -0.0 and +0.0 as equal.
    return {'bytes_hex':value.tobytes(order='C').hex(),
            'shape':list(value.shape), 'dtype':value.dtype.str}


def _binding(states, noise):
    return {'noise':float(noise), 'numpy_version':np.__version__, 'schemes':[
        {'name':name,'phi':_complex_array(phi),'W':_complex_array(W),'no_ris':no_ris}
        for name,(phi,W,no_ris) in states.items()]}


def _restore(snapshot, binding, names, budget, rng):
    if not isinstance(snapshot,dict) or snapshot.get('schema') != 'paired-mc-accepted-draw-v1':
        raise ValueError('invalid paired Monte Carlo checkpoint schema')
    if snapshot.get('binding') != binding or snapshot.get('budget') != budget:
        raise ValueError('paired Monte Carlo checkpoint input or budget mismatch')
    count=snapshot.get('next_draw'); samples=snapshot.get('samples'); sums=snapshot.get('received_power_sums')
    if (type(count) is not int or not 0 <= count <= budget or not isinstance(samples,dict) or
            not isinstance(sums,dict) or list(samples) != names or list(sums) != names):
        raise ValueError('invalid paired Monte Carlo checkpoint structure')
    restored_samples={}; restored_sums={}
    for name in names:
        series=samples[name]
        if (not isinstance(series,list) or len(series)!=count or
                any(type(x) not in (int,float) or not math.isfinite(x) for x in series)):
            raise ValueError('invalid retained Monte Carlo rate samples')
        power=np.asarray(sums[name],dtype=np.float64)
        if power.shape!=(16,16) or not np.all(np.isfinite(power)) or np.any(power<0):
            raise ValueError('invalid retained Monte Carlo power accumulation')
        restored_samples[name]=list(series);restored_sums[name]=power.copy()
    try:
        rng.bit_generator.state=copy.deepcopy(snapshot['rng_state'])
    except (KeyError,TypeError,ValueError) as error:
        raise ValueError('invalid retained Monte Carlo RNG state') from error
    return count,restored_samples,restored_sums


def paired_draws(config,U,noise,states,sample_scenario,effective_rows,instantaneous_evaluate,
                 *,resume_state=None,checkpoint_hook=None,checkpoint_interval=100):
    """Return original rate samples and power sums; resume only accepted draws."""
    t=config['tuned_not_reported'];budget=t['monte_carlo_realizations']
    if type(budget) is not int or budget <= 0 or type(checkpoint_interval) is not int or checkpoint_interval <= 0:
        raise ValueError('invalid declared Monte Carlo budget or checkpoint interval')
    rng=np.random.default_rng(np.random.SeedSequence([int(t['seed']),int(U),271828]))
    binding=_binding(states,noise);names=list(states)
    if resume_state is None:
        start=0;samples={name:[] for name in states};rp={name:np.zeros((16,16)) for name in states}
    else:
        start,samples,rp=_restore(resume_state,binding,names,budget,rng)
    for draw_index in range(start,budget):
        draw=sample_scenario(config,rng)
        for name,(phi,W,no_ris) in states.items():
            hu=draw['direct'] if no_ris else effective_rows(draw['direct'],draw['cascade'],phi)
            samples[name].append(instantaneous_evaluate(hu,draw['nhu'],W,noise)['hu_sum_rate'])
            rp[name]+=abs(np.vstack((hu,draw['nhu']))@W)**2
        count=draw_index+1
        if checkpoint_hook is not None and (count % checkpoint_interval == 0 or count == budget):
            checkpoint_hook(count,{'schema':'paired-mc-accepted-draw-v1','budget':budget,'next_draw':count,
                'binding':copy.deepcopy(binding),'rng_state':copy.deepcopy(rng.bit_generator.state),
                'samples':{name:[float(x) for x in samples[name]] for name in names},
                'received_power_sums':{name:rp[name].tolist() for name in names}})
    return samples,rp
