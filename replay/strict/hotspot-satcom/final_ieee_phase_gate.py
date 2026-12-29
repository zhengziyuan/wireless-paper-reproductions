"""Conditionally bind the recorded-phase audit to each final-IEEE start.

The tolerance is supplied by the caller, not attributed to the paper. This
does not independently re-evaluate the reported power or SINR and does not
establish physical, convergence, or publication-reference agreement.
"""
import copy
import math
import sys
from pathlib import Path

_AUDIT = Path(__file__).resolve().parents[2] / 'tools' / 'hotspot-final-ieee-physical-gate-v1'
sys.path.insert(0, str(_AUDIT))
from recorded_physical_gate import assess_start


def validate_tolerance(tolerance):
    if type(tolerance) not in (int, float):
        raise ValueError('explicit finite nonnegative squared-magnitude tolerance required')
    try:
        value = float(tolerance)
    except (OverflowError, ValueError):
        raise ValueError('explicit finite nonnegative squared-magnitude tolerance required') from None
    if not math.isfinite(value) or value < 0:
        raise ValueError('explicit finite nonnegative squared-magnitude tolerance required')
    return value


def gate_start(record, scheme, start_id, tolerance):
    """Preserve the originally reported checks; unknown never becomes a pass."""
    tolerance = validate_tolerance(tolerance)
    if not isinstance(record, dict):
        raise ValueError('start receipt must be a dictionary')
    result = copy.deepcopy(record)
    original = result.get('original_checks_before_phase')
    if original is None:
        original = copy.deepcopy(result.get('checks'))
    if not isinstance(original, dict):
        original = {}
    audit_input = dict(result, checks=original)
    assessment = assess_start(audit_input, scheme, squared_magnitude_tolerance=tolerance)
    if type(result.get('start_id')) is not int or result['start_id'] != start_id:
        assessment['gate'] = False
        assessment['requested_start_id_matches'] = False
    else:
        assessment['requested_start_id_matches'] = True
    result['original_checks_before_phase'] = original
    result['conditional_phase_assessment'] = assessment
    result['checks'] = dict(original, physical_constraint_pass=assessment['gate'])
    return result
