"""Explicit final-publication numerical defaults; no optimizer is invoked.

These defaults do not resolve the printed statistical-model/SOC discrepancy,
author geometry, author source, or original-figure agreement.
"""
import copy
import math

VARIANT = 'final-IEEE-fig10-global-defaults-3dB-0dB-v1'


def scene_from_config(config, u, beta):
    if config.get('scenario_variant') != VARIANT:
        raise ValueError('final IEEE scenario variant required')
    p = config['reported']
    expected = {'kappa_ground_db': 0, 'nhu_statistical_sinr_db': 3,
                'nhu_sinr_db': 3, 'N': 16, 'J': 16, 'M': 25}
    if any(type(p.get(k)) not in (int, float) or p.get(k) != value
           for k, value in expected.items()):
        raise ValueError('final-IEEE nominal case requires 0 dB ground factor, 3 dB NHU targets, N=J=16 and M=25')
    mc = config.get('tuned_not_reported', {}).get('monte_carlo_realizations')
    if type(mc) not in (int, float) or mc != 1000:
        raise ValueError('full recorded 1000-draw evaluation budget required')
    if type(u) is not int or not 1 <= u <= 6 or type(beta) not in (int, float) or not math.isfinite(beta):
        raise ValueError('invalid case coordinates')
    scene = copy.deepcopy(config)
    scene['reported'].update(U=u, K=16-u, kappa_satellite_db=beta,
                             kappa_ground_db=0, nhu_statistical_sinr_db=3)
    return scene
