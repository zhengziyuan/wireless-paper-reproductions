"""Re-evaluate the continuous competitors on the offset rectangle."""
import numpy as np
import coordinates
from six import MODES,need,scenario,receive

LIMITS=([-1.6,-1.6],[1.6,2.4])


def examine(x,g,mode,record):
    need(record['converged']and record['termination']=='fractional_increase'and
        record['certificate_misses']==0,'trajectory must have its original certificates')
    need(x.shape[1:]==(6,2)and np.isfinite(x).all(),'dimensions')
    error=max(float(np.max(np.asarray(LIMITS[0])-x)),float(np.max(x-np.asarray(LIMITS[1]))))
    if error>0:return None
    sc=scenario(6,5,g,100.)
    diag=coordinates.audit(x,sc,1.,mode,bounds=LIMITS)
    need(record['coordinates']==diag['count'],'update count')
    obj=coordinates.objective(x,sc,1.,mode)
    err=float(abs(obj-record['objective']).max())
    rates,stats=receive(g,x[-1],mode)
    err_rate=float(abs(rates-record['samples']).max())
    need(err_rate<1.e-8 and abs(stats['mean']-record['mean'])<1.e-9,'receiver')
    ok=bool(diag['first_stop']and err<1.e-8 and diag['min_increment']>=-1.e-6
            and diag['min_lower_slack']>=-1.e-6 and diag['sweep_identity_error']<1.e-8
            and not diag['gap_exceedances']and not diag['primal_exceedances'])
    return dict(diag,**stats,sample_error=err_rate,positions=x[-1].tolist(),
                step_error=err,numerical=ok,largest_violation=max(0.,error))

def solve_missing(job,cfg,carry):
    from core import optimize,instantaneous
    from run import scenario
    assert job['figure']==20 and job['N']==6 and job['M']==5 and job['kappa']==100
    assert tuple(job[k]for k in ('region_lower','region_upper'))==LIMITS
    n,m=job['N'],job['M']
    c,t=scenario(cfg,n,m,job['kappa'],job['power'],job['A'],job['geometry'])
    c.update(region_lower=job['region_lower'],region_upper=job['region_upper'])
    z=np.array(job['nlos_re'])+1j*np.array(job['nlos_im'])
    assert z.shape==(1000,n,m)
    result={}
    for index,mode in enumerate(('MRT','ZF')):
        if carry & (1<<index):
            continue
        end,h=optimize(t,c,mode)
        y=instantaneous(end,c,z,mode)
        updates=h['coordinate_updates'];bad=0
        assert len(updates)==(len(h['positions'])-1)*n
        for j,x in enumerate(updates):
            assert (x['sweep'],x['antenna'])==divmod(j,n)
            z0=x['certificate']
            if not (x['original_subproblem_unchanged'] and x['solver_status']=='certified_global_2d' and
                 z0['global_objective_gap_upper_bound']<=z0['global_objective_gap_tolerance'] and
                 z0['maximum_normalized_constraint_violation']<=z0['normalized_constraint_tolerance']):
                bad+=1
        result[mode]=dict(objective=h['objective'],positions=h['positions'],termination=h['termination'],
            converged=bool(h['converged']),coordinates=len(updates),certificate_misses=bad,
            samples=y['sample_sum_rates'],mean=y['mean_sum_rate'],max_power_error=max(abs(v-1.) for v in y['powers']),
            max_leakage=max(y['off_diagonal_amplitude']))
    return result

