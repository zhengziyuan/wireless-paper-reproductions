"""Apply one original fixed-BS no-RIS run, recording the actual stopping tests."""
from pathlib import Path
import json
import sys
import numpy as np


def compact_block(x):
    d=x['W']
    trace=np.array(d['objective'])
    steps=d['QCQP']
    assert len(trace)==len(steps)+1 and len(steps)==d['iterations']<=10000
    assert np.min(np.diff(trace))>=-1.e-7
    assert x['RIS']['applicable'] is False and x['RIS']['converged']
    assert x['rotation']['converged']and x['rotation']['iterations']==1
    return dict(amplitude=x['iota'],start=d['objective'][0],end=d['objective'][-1],
          iterations=d['iterations'],termination=d['termination_reason'],converged=d['converged'],
          relative_objective=d['relative_objective_improvement'],relative_step=d['relative_step'],
          max_stationarity=max(t['stationarity_residual']for t in steps),
          min_change=float(np.diff(trace).min()),peak_power=max(t['power']for t in steps),
          bisections=sum(t['bisection_steps']for t in steps))


def scenario_at(i,root):
    sys.path.insert(0,str(root))
    from figures import cases,make_scenario
    config=json.loads((root/'full_config.json').read_bytes())
    assert 0<=i<2000 and config['channel_realizations']==100
    family=('power-b0','power-b2','bs-count','users')[i//500]
    item=cases(config,family)[i//100%5]
    c=make_scenario(item,config,i%100)
    assert c['rho']==10 and c['AO_solver']==dict(maximum_iterations=500,relative_tolerance=.00001)
    assert c['W_solver']==dict(maximum_iterations=10000,relative_tolerance=1.e-6,bisection_tolerance=1.e-12)
    assert c['verification_tolerance']==1.e-7 and c['initial_angles']==[0]*6
    assert c['initial_sensing_amplitude']==.1 and c['initial_pseudoinverse_tolerance']==1.e-12
    c['br_gain_re']=[0.]*2
    c['br_gain_im']=[0.]*2
    return c


def original(i,root):
    c=scenario_at(i,root)
    from core import initialize,evaluate,optimize
    w0,t0,a0=initialize(c)
    lower=np.zeros(6)
    w,t,a,h=optimize(c,lower,lower,False)
    assert np.all(a==0) and np.all(t==1)
    val=evaluate(w,t,a,c)
    assert abs(val['utility']-h['utility'][-1])<1.e-12
    return dict(index=i,initial_re=w0.real.tolist(),initial_im=w0.imag.tolist(),w_re=w.real.tolist(),w_im=w.imag.tolist(),
        objective=h['utility'],iterations=h['iterations'],ao_stop=h['converged'],full=h['full_converged'],
        rate=val['rate'],nmse=val['nmse'],iota=val['iota'],sinr=val['sinr'].tolist(),
        blocks=[compact_block(k)for k in h['blocks']])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('checks need assertions enabled')
    folder=Path(__file__).resolve().parents[5]/'strict'/'rotatable-isac'
    print(json.dumps(original(int(sys.argv[1]),folder),allow_nan=False))
