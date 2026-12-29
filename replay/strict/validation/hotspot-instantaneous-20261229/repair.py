"""Revisit one explicitly selected 20 dB realization from its preserved input."""
import numpy as np
import core
from rebuild import decode,c2,scene,evaluate,stream
from lifted import affine,solve,randomized,value
from check_lift import check_one


def aperture(cfg):
    reported = cfg['reported']
    if (reported['kappa_satellite_db'] != 20 or reported['subsurface_elements'] != [200,140]
            or 'subsurface_element_count' in reported):
        raise ValueError('20 dB base geometry required')
    return dict(cfg,reported=dict(reported,subsurface_element_count=200*140))


def certified(c,B,phi):
    """Reject invalid trial points in the inner equation solver.

    Check the incumbent log domain first. A bad trial in the root
    refinement is discarded. Every replacement must satisfy the same
    correlation cone and tangent gap test.
    """
    z=np.r_[phi.conj(),1.+0j]
    value(c,B,np.outer(z,z.conj()))
    try:
        return solve(c,B,phi)
    except ValueError as err:
        cause=str(err)
        if not (cause.startswith('missing full-cone bound') or cause=='log domain'):
            raise
        from polish import tangent_newton
        try:
            V,report=tangent_newton(c,B,phi)
        except (ValueError,np.linalg.LinAlgError):
            from sdp_factor import factor
            V,report=factor(c,B,phi)
            report['rank_one_proposal_rejected']=True
        report['prior_proposal']='log domain' if cause=='log domain' else 'missing full-cone bound'
        return V,report


def phase_step(cfg,q):
    i=q['index']
    f,rng=scene(cfg,q['prior'])
    phi,W,a=[decode(q[k])for k in ('phi','w','a')]
    for count,normal in enumerate(stream(rng),1):
        if count==q['iteration']:break
    args=f['direct'],f['cascade'],W,a,1.
    before=core.phase_surrogate(args[0],args[1],phi,W,a,1.)
    c,B=affine(*args)
    u=np.r_[phi.conj(),1]
    assert abs(value(c,B,np.outer(u,u.conj()))[0]-before)<1e-9
    V,report=certified(c,B,phi)
    selected=randomized(V,normal,*args,phi,report)
    R=core.phase_surrogate(args[0],args[1],selected,W,a,1.)
    s,rate,power,_=evaluate(f,selected,W)
    assert abs(R-report['rounded'])<=1e-9 and abs(before-report['incumbent'])<1e-9
    assert rate>=q['history'][-1]-1e-5 and rate>=R-1e-5 and s[6:].min()>=10**.3-1e-5 and power<=100+1e-5
    sent=dict(index=i,iteration=q['iteration'],V=c2(V),report=report,
              selected=c2(selected),rate=rate,power=power,sinr=s.tolist())
    check_one(cfg,q,sent)
    return sent
