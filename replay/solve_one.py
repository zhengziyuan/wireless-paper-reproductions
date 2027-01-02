"""Solve one example for one paper on the CPU. No plots are read.

These examples make a new numerical solve easy to inspect. Most are
smaller than a complete figure. Full settings and sample counts remain
in each experiment's own entry point.
"""
import argparse
import json
import os
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'coverage'))
from labels import COMM,SENSE,MA,ISAC,COOP,HOT
from scope import PAPERS,need


def path_to(stem):
    sys.path.insert(0,str(ROOT/'origins'/stem))


def hotspot():
    path_to('hotspot')
    from shared_model import precheck
    from physical_sweep import experiment
    import numpy as np
    limits=precheck(20,1)['bounds']
    # The interval tests all beam directions, including those which would
    # dedicate the whole power budget to the protected users.
    b=next(t for t in limits if t['watts']==100.)
    need(b['lower']<=b['upper']<10**.3,'statistical admission control')
    actual=experiment('4b',6,8)
    path_to('hotspot/minimum')
    from deliver import solve
    floored=solve(2,8)['parts'][0]
    rs=np.asarray(floored['rates'])
    need(floored['floor']==1. and rs.min()>=1.-1.e-8,'per-user coverage')
    names=('Direct','Random','Trust','AO20','Alternating','Joint')
    rates={n:float(np.mean(actual['raw'][n]))for n in names}
    return dict(statistical_case13=dict(
                protected_only_100W_dB=[float(10*np.log10(b[k]))for k in ('lower','upper')],
                requested_dB=3,simultaneous=False),
                minimum_service=dict(target=1.,draws=8,lowest=float(rs.min()),
                      sum_rate=float(rs.sum(axis=1).mean()),stopped=sum(floored['stopped'])),
                instantaneous_six_hotspots=dict(figure='4b',draws=8,sum_rate=rates,
                      stopped={k:v['stops']for k,v in actual['methods'].items()}))


def cooperative():
    path_to('coop/propagation')
    from wave_solve import codes,solve_one
    group,index,cfg=codes()[35]
    z=solve_one(cfg,index,'sphere')
    need(cfg.leo_db==20 and cfg.limit==.01 and cfg.power==50,'interference control')
    values={k:v['sinr']for k,v in z['methods'].items()}
    return dict(figure=4,settings=z['settings'],starts=z['attempts'],per_user=values,
                weakest={k:min(t)for k,t in values.items()})


def position():
    path_to('ma')
    from historical import solve,load_bank
    import numpy as np
    from improve import optimize,tiled,population,settings,score
    bank=load_bank()
    q=solve('p-100-30',bank,range(2))
    n,m,k,p,A=settings(q)
    u,b,z=population(bank,n,m,range(2))
    data={}
    for mode in ('MRT','ZF'):
        pitch=q['setup']['pitch']
        starts=dict(warm=np.asarray(q[mode]['positions']),spread=tiled(n,pitch,2))
        if pitch!=.5:starts['compact']=tiled(n,.5,2)
        result=optimize(mode,n,u,b,k,p,A,starts)
        old=np.asarray(q[mode]['objective'])
        change=result['objective']-old
        need(change.min()>=-1.e-8,'retention of the slow objective')
        rates,norm,leak=score(result['t'],u,b,z,k,p,mode)
        data[mode]=dict(mean_slow_gain=float(change.mean()),mean_fast=float(rates.mean()),
           stopped=sum(bool(d['stationarity'])for d in result['audit']),
           power_error=float(norm),leakage=float(leak))
    return dict(figure=5,apertures=2,scattering_draws_per_layout=10,
        experiment='coordinate moves followed by joint position refinement',
        initial_fast={k:float(np.mean(q[k]['mean']))for k in ('MRT','ZF')},refined=data)


def rotation():
    path_to('isac')
    from experiments import solve,layout
    r,states=solve(42,[1,2])
    path_to('isac-kkt')
    from newton_phase import search
    checks=[]
    for i in range(2):
        x=layout()[0][42].active([i+1])
        state=tuple(states[k][i]for k in ('w','phase','angle'))
        updated,report=search(x,state)
        obs=x.diagnostics(*(v[None]for v in updated))
        item={k:float(obs[k][0])for k in ('rate','nmse','utility','power_error','modulus','box')}
        need(abs(item['utility']-item['rate']+10*item['nmse'])<1.e-7,'refined utility')
        item.update(steps=report['steps'],reason=report['reason'],gain=report['gain'],
                    residual=report['final'],branch_residual=report['horizon'])
        checks.append(item)
    m=r['means']
    need(abs(m['utility']-m['rate']+10*m['nmse'])<1.e-7,'physical utility')
    return dict(figure=3,id=42,b=2,power_dBm=30,channels=2,
           experiment='independent joint rotation',utility=m['utility'],
           rate=m['rate'],nmse=m['nmse'],joint_stop_fraction=m['joint_stop'],
           residuals=r['worst'],second_order=checks)


def communication():
    path_to('mis')
    from comm_grid import design
    base=design('2x2-0x0-4')
    actual=design('2x2-1x1-4',base)
    need(actual['score']>=base['score']-1.e-7,'embedded fixed solution')
    return dict(figure=8,users=4,initial_starts=6000,unit='linear SNR',
          fixed=base['score'],sliding=actual['score'],per_user=actual['per_user'],
          schedule=actual['certificate']['schedule'],passed=actual['certificate']['passed'])


def sensing():
    path_to('mis')
    from sense_grid import experiment,cases
    a=experiment(cases()[0])
    return dict(scene=a['scene'],experiment='screen and refine on nine targets',
        worst_dB={k:z['solution']['worst']for k,z in a['designs'].items()},
        offsets={k:z['solution']['schedule']for k,z in a['designs'].items()},
        passed={k:z['certificate']['passed']for k,z in a['designs'].items()})


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('paper',choices=PAPERS)
    cli.add_argument('--output',type=Path,help='also write the summary to a new file')
    opt=cli.parse_args()
    if opt.output and (opt.output.exists()or opt.output.resolve().is_relative_to(ROOT)):
        cli.error('choose a new file outside replay/')
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[name]='1'
    jobs={HOT:hotspot,COOP:cooperative,MA:position,ISAC:rotation,COMM:communication,SENSE:sensing}
    from example_inputs import inputs,record
    with inputs(opt.paper) as opened:
        result=jobs[opt.paper]()
    data=json.dumps(dict(paper=opt.paper,example=result,dependencies=record(opened)),indent=2,allow_nan=False)+'\n'
    if opt.output:
        with opt.output.open('x',encoding='utf8',newline='\n')as f:f.write(data)
    print(data,end='')


if __name__=='__main__':main()
