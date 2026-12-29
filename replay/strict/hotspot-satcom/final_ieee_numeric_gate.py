"""Reject malformed/nonfinite final-IEEE saved states without changing a solver.

This checks basic numerical domains and shapes only. It does not independently
recompute power, SINR, objectives, feasibility, or agreement with the paper.
"""
import copy
import math
import numbers


def _scalar(value, *, positive=False, nonnegative=False):
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        return False
    try:
        if not math.isfinite(value):
            return False
        if positive and value <= 0 or nonnegative and value < 0:
            return False
    except (OverflowError, TypeError, ValueError):
        return False
    return True


def _vector(value, length, *, nonnegative=False):
    if value is None:
        return None
    if isinstance(value, (str, bytes, dict)):
        return False
    try:
        if len(value) != length:
            return False
        return _combine(_scalar(item, nonnegative=nonnegative) for item in value)
    except (TypeError, ValueError):
        return False


def _beam_matrix(value, n, j):
    if value is None:
        return None
    if not isinstance(value, dict):
        return False
    real, imag = value.get('real'), value.get('imag')
    if real is None or imag is None:
        return None
    try:
        if len(real) != n or len(imag) != n:
            return False
        return _combine(check for a, b in zip(real, imag)
                        for check in (_vector(a, j), _vector(b, j)))
    except (TypeError, ValueError):
        return False


def _combine(values):
    values = tuple(values)
    if any(value is False for value in values):
        return False
    if any(value is not True for value in values):
        return None
    return True


def noise_is_valid(noise):
    """A missing/invalid noise value may not be used by a solver."""
    return _scalar(noise, positive=True)


def gate_numerical_start(record, *, noise, n, j):
    """Attach a three-valued basic numerical gate to a phase-checked start."""
    if not isinstance(record, dict):
        raise ValueError('start receipt must be a dictionary')
    if type(n) is not int or type(j) is not int or n < 1 or j < 1:
        raise ValueError('positive matrix dimensions required')
    result = copy.deepcopy(record)
    state = result.get('final_state')
    state = state if isinstance(state, dict) else {}
    evaluation = result.get('evaluation')
    evaluation = evaluation if isinstance(evaluation, dict) else {}
    checks = result.get('checks')
    checks = dict(checks) if isinstance(checks, dict) else {}
    prior = checks.get('physical_constraint_pass')
    prior = prior if type(prior) is bool else None
    domains = {
        'beam_matrix_finite_and_shape': _beam_matrix(state.get('W'), n, j),
        'total_power_finite_nonnegative': _scalar(evaluation.get('total_power'), nonnegative=True),
        'sinr_finite_nonnegative_and_shape': _vector(evaluation.get('sinr'), j, nonnegative=True),
        'hu_sum_rate_finite_nonnegative': _scalar(evaluation.get('hu_sum_rate'), nonnegative=True),
        'noise_finite_positive': noise_is_valid(noise),
    }
    gate = _combine(domains.values())
    result['conditional_numerical_assessment'] = {
        'checks': domains,
        'gate': gate,
        'observed_noise': noise,
        'independent_power_sinr_or_reference_verification': False,
        'full_paper_pass': False,
    }
    checks['physical_constraint_pass'] = _combine([prior, gate])
    result['checks'] = checks
    return result
