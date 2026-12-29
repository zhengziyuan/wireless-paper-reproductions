"""Paired 1 W designs, uncorrelated receiver on a supplied input."""
import numpy as np
from block_moves import run_group, OPT
from physics import fixed_positions


def design(jobs,cfg):
    from run import scenario
    from core import instantaneous
    assert cfg['maximum_AO_iterations']==10000 and cfg['fractional_increase_threshold']==5e-5
    assert cfg['verification_tolerance']==1e-6
    assert cfg['convex_solver']==OPT['convex_solver']
    assert cfg['interpretations']['mrt_curvature']=='equation_29a_max_eigenvalue'
    assert cfg['interpretations']['zf_spacing']=='P5n_with_equation_30_spacing'
    scenes=[]
    args=[]
    result=[]
    for job in jobs:
        n,m=job['N'],job['M']
        assert n==8 and (job['figure'],m) in ((12,7),(14,5)) and job['power']==1 and job['A']==2
        assert not {'estimated_geometry','antenna_position_error','initial_positions'}.intersection(job)
        c,x=scenario(cfg,n,m,job['kappa'],job['power'],job['A'],job['geometry'])
        assert np.array_equal(x,fixed_positions(n)) and c['region_upper']==[2,4]
        assert c['minimum_distance']==.5 and c['wavelength']==1
        z=np.asarray(job['nlos_re'])+1j*np.asarray(job['nlos_im'])
        assert z.shape==(1000,n,m)
        sc=np.asarray(c['directions']),np.asarray(c['beta'])/np.asarray(c['noise']),job['kappa'],z
        scenes.append(sc)
        args.append((c,z))
        result.append({})
    for mode in ('MRT','ZF'):
        blocks=run_group(scenes,8,mode)
        for i,h in enumerate(blocks):
            c,z=args[i]
            pos=h['positions']
            rate=instantaneous(pos[-1],c,z,mode)
            gap,primal,change,lower=h['certificate']
            assert gap<=1 and primal<=1 and min(change,lower)>=-1e-6
            result[i][mode]=dict(objective=h['objective'].tolist(),positions=pos.tolist(),
                termination='fractional_increase' if h['converged'] else 'configured_iteration_cap',
                converged=h['converged'],coordinates=(len(pos)-1)*8,certificate_misses=0,
                samples=rate['sample_sum_rates'],mean=rate['mean_sum_rate'],
                max_power_error=max(abs(v-1.) for v in rate['powers']),
                max_leakage=max(rate['off_diagonal_amplitude']),
                edge_solver_count=h['edge_solver_count'],first_certificate=h['certificate'])
    return result
