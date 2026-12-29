"""Statistical design and independent receiver evaluation for Figure 19."""
import argparse
from pathlib import Path
import sys
import math
import json
import numpy as np
if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from physics import channel, mobile, scenario, generated
from ranking import MODES, graph, primitives, operands, certify, need
from portable import compress, audit


def job_for(d, g):
    need(type(d) is int and 3 <= d <= 9 and 0 <= g < 100, 'label')
    distance, theta, phi, _, _ = generated(4, 3, g)
    return dict(N=4,M=3,power=1.,kappa=100,figure=19,point=d,realization=g,
                brute_force_D=d,region_lower=[-1.6,-1.6],region_upper=[1.6,1.6],
                geometry=dict(distances_m=distance.tolist(),elevation=theta.tolist(),azimuth=phi.tolist()))


def receiver(sc, positions, mode):
    r, p, z = mobile(channel(positions,sc), 1., mode)
    need(np.isfinite(r).all() and r.shape == (1000,) and r.min()>0, 'rate')
    power = float(abs(p-1).max())
    leak = float(z.max()) if mode == 'ZF' else 0.
    need(power < 1e-8 and leak < 1e-9,'beam constraints')
    return dict(mean=float(r.mean()), sample_error=None, power_error=power, leak=leak), r


def solve(job, frozen=None):
    from portable import decode
    if frozen is None:
        frozen = compress({m:primitives(job,m) for m in MODES})
    sc = scenario(4,3,job['realization'],100.)
    out = {}
    for m in MODES:
        o = decode(frozen,m)
        result = certify(o,m)
        p, q = map(int,result.pop('exact_product'))
        points = o['grid'][result['winner']]
        check, _ = receiver(sc,points,m)
        out[m] = dict(physical_x=points.tolist(),statistical=math.log2(p/q),**result,**check)
        out[m].pop('below')
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('D', type=int)
    ap.add_argument('geometry',type=int)
    ap.add_argument('--frozen',action='store_true',help='use the archived Python phasors instead of regenerating binary64 primitives')
    args = ap.parse_args()
    config = job_for(args.D, args.geometry)
    packet = None
    if args.frozen:
        from panel import raw
        packet = raw(100*(args.D-3)+args.geometry)['python']
    print(json.dumps(solve(config,packet),indent=2))
