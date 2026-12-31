"""Choose a common protected-user requirement from channel data alone."""
import numpy as np
import json
from pathlib import Path
from uplink import model,protect,need

HERE=Path(__file__).resolve().parent


def calibrate(C,budget=12.5):
    # Bracket the max-min protected-user SINR at half the historical power.
    # A price certificate on the upper side is required. We use an explicit
    # bracketing tolerance and do not need to resolve an exact boundary tie.
    low=0.;high=.5
    result=protect(C,high,budget)
    if result['feasible']:return dict(low=.5,high=None,primal=result)
    upper=result
    for _ in range(17):
        middle=(high+low)*.5
        result=protect(C,middle,budget)
        if result['feasible']:low=middle;primal=result
        else:high=middle;upper=result
    return dict(low=low,high=high,primal=primal,dual=upper)


def schedule(scenes):
    probes=[]
    for db in (0,10,20):
        for scene in scenes:
            C=model(scene,db)['protected']
            probes.append(dict(db=db,U=scene['U'],**calibrate(C)))
    level=min(z['low']for z in probes)
    need(0<level<=.5,'positive common requirement')
    checks=[]
    for z in probes:
        u=z['U'];db=z['db']
        C=model(scenes[u-1],db)['protected']
        for kind,tau in [('historical',.5),('common',level),('high',10.**.3)]:
            # Four times the power and one quarter of each link covariance leave
            # all ratios unchanged. High tests only the stronger QoS constraint.
            res=protect(C,tau,25.)
            checks.append(dict(profile=kind,target=tau,db=db,U=u,**res))
    return dict(probes=probes,common=level,admission=checks)


if __name__=='__main__':
    result=schedule(json.loads((HERE/'scenes.json').read_bytes()))
    print('Uniform target',result['common'])
    for z in result['admission']:
        print(z['profile'],z['db'],z['U'],z['feasible'],z.get('required',z.get('lower')))
