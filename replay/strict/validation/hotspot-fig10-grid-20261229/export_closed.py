"""Export numerical witnesses only. Audit all local receipts before dropping runtime identifiers."""
from pathlib import Path
import argparse
import os
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'hotspot-satcom'))
import numpy as np
from geometry_authorization import _unpack
from twostage_phase_checkpoint import _unpack_array
from bounded_job import encode,sha,strict_json
from fig10_independent import require


def cpx(z):
    z=np.asarray(z)
    require(np.all(np.isfinite(z)),'nonfinite in packet')
    return {'real':z.real.tolist(),'imag':z.imag.tolist()}
def read(p):return strict_json(p.read_bytes())
def proj(z):return _unpack_array(z,(16,16))
def ph(z):return _unpack_array(z,(25,))
def gradient(row,stop=None):
    return dict(phi=cpx(ph(row['phi'])),gradient=cpx(ph(row['gradient'])),value=row['value'],
                iterations=row['next_iteration'],backtracks=row['backtracks'])
def qt_record(e):
    info=e['solver_record']
    return dict(W=cpx(proj(e['W'])),solver=info['solver'],solver_status=info['status'],
                attempts=[dict(solver=row['backend'],accepted=row['accepted'],status=row.get('status','error'))
                          for row in info['same_problem_numerical_attempts']],
                primal=info['constraint_max_relative_violation'],bound=info['qt_bound_max_violation'])
def packet(home,case_id,end):
    base=home/'hotspot-final-ieee-v1/fig10-guarded-v2'
    U=(case_id-1)%6+1
    beta=(case_id-1)//6*10
    case=base/f'final-IEEE-fig10-3dB-0dB-v1/U{U}-beta{beta}'
    history=base/f'history/U{U}-beta{beta}'
    require(case.resolve(strict=True)==case and history.resolve(strict=True)==history,'redirected case')
    digest={}
    for p in case.rglob('*'):
        require(not p.is_symlink() and not p.is_junction() and p.resolve()==p,'redirected checkpoint')
        if p.is_file():
            require(p.suffix=='.json' and p.stat().st_size<=8*1024**2,'unexpected checkpoint')
            digest[p.relative_to(case).as_posix()]=sha(p.read_bytes())
    state=sha(encode(digest))
    seen=[];prev=end;stats=[]
    while prev!='NEW':
        require(re.fullmatch(r'[0-9a-f]{32}:[0-9a-f]{64}',prev),'handoff ID')
        run_id,h=prev.split(':')
        require(run_id not in seen,'cycle')
        seen.append(run_id)
        folder=history/run_id
        require(folder.resolve(strict=True)==folder and all((folder/k).resolve(strict=True)==folder/k for k in
                    ('handoff.json','out.json','terminal.json','released-owner.json')),'redirected stage')
        raw=(folder/'handoff.json').read_bytes()
        require(h==sha(raw),'bad handoff')
        entry=strict_json(raw)
        if prev==end:require(state==entry['state'],'tree changed')
        term=(folder/'terminal.json').read_bytes()
        require(entry['terminal']==sha(term) and entry['output']==sha((folder/'out.json').read_bytes()),'bad receipt')
        t=strict_json(term)
        require(t['all_job_processes_stopped'] and t['job_closed'] and t['stop_reason'] is None
                and t['returncode'] in ((0,1) if prev==end else (75,)) and t['max_write_bytes']<24*2**20 and t['minimum_free_bytes']>101*2**30,'unclosed job')
        require((folder/'released-owner.json').is_file(),'unreleased owner')
        stats.append(dict(stage=entry['stage'],checked=entry['checks'],checkpoint_bytes=entry['checkpoint_bytes'],
                          job_bytes=t['max_write_bytes'],elapsed=t['elapsed']))
        prev=entry['predecessor']
    require(len(seen)>=1+(16-U)+3*(U+1)+1 and len(seen)==len(list(history.iterdir())),
            'missing accepted stages')
    require(stats[0]['stage']=='evaluate' and stats[-1]['stage']=='scenario','case stages')
    snap=read(case/'guarded-scenario-v1.json')
    contract=snap['contract']
    scene=_unpack(snap['scenario'])
    x=scene['mean_inputs']
    inputs={k:cpx(v) if np.iscomplexobj(v) else v.tolist() for k,v in x.items()}
    projections=[]
    for k in range(16-U):
        row=read(case/f'projector-staging-v1/projector-{k:04d}.json')
        projections.append(dict(user=k,P=cpx(proj(row['projector'])),diagnostic=row['diagnostic']))
    scene_rec=dict(U=U,K=16-U,N=16,J=16,M=25,satellite_db=beta,ground_db=0,nhu_db=3,total_power_w=100,
                   noise=1,scenario_seed=3309957,monte_carlo=1000,author_coordinates_recovered=False,
                   mean_inputs=inputs,phases=cpx(np.array(_unpack(snap['start_phases']))),
                   projector_square=cpx(_unpack(snap['projector'])))
    complete=read(case/'complete-case.json')
    starts={}
    metrics={}
    for name in ('NoRIS','TwoStage','AO'):
        records=complete['case']['schemes'][name]
        public=records.get('independent_MC')
        metrics[name]=None if public is None else dict(selected_id=records['ensemble']['selected_start_id'],rate=records['evaluation']['hu_sum_rate'],
                           samples=public['hu_rate_samples'],sample_mean=public['exact_ergodic_sum_rate_estimate'],
                           empirical_ratio=public['ratio_of_empirical_expected_powers_sum_rate'],se=public['standard_error'])
        for sid in range(U+1):
            label=f'{name}-start{sid}'
            record=read(case/(label+'.json'))['actual_start']
            require(record==records['all_start_records'][sid],'start disagreement')
            if 'exception' in record:
                starts[label]=dict(scheme=name,start_id=sid,checks=record['checks'],failure=record['exception_type'])
                continue
            obj={f:record[f] for f in ('scheme','start_id','checks','initial_state','final_state','evaluation','history')}
            obj['initial_evaluation']=record['initial_feasibility_proof']['evaluation']
            obj['stops']=record['status']['blocks']
            obj['events']=[]
            if name=='TwoStage':
                phase=case/(label+'-phase')
                done=read(phase/'finished.json')
                final=read(phase/('phase-%06d.json'%done['sequence']))
                obj['phase']=gradient(final['state'])
            folder=case/(label+('-outer' if name=='AO' else '-qt'))
            for p in sorted(folder.glob('event-*.json')):
                event=read(p)
                v=event['payload']
                k=event['kind']
                if k=='initial':
                    obj['qt_initial_objective']=v['objective']
                if k=='qt_accepted':
                    obj['events'].append(qt_record(v))
                    if 'objective' in v:obj['events'][-1]['objective']=v['objective']
                elif k=='rgd_accepted':
                    obj['events'][-1]['phase']=gradient(v['state'])
                elif k=='outer_accepted':
                    obj['events'][-1]['objective']=v['objective']
            starts[label]=obj
    env=snap['runtime']
    metadata=dict(packages=env['packages'],python=env['python'].split()[0],threads=env['threads'],
                  algorithm='corrected_QT_erratum_NOT_original_printed_invalid_SOC',paper_pass=False,
                  phase_squared_tolerance=1e-12,reviewed_jobs=len(seen),init='all 0..U',
                  independent_reference_used_in_design=False,source_sha256=contract['executed_source_hashes'],
                  checkpoint_bytes=sum(q['checkpoint_bytes'] for q in stats),
                  maximum_job_write_bytes=max(q['job_bytes'] for q in stats),
                  stages_in_order=[q['stage'] for q in stats[::-1]])
    return dict(metadata=metadata,inputs=scene_rec,projectors=projections,starts=starts,monte_carlo=metrics,
                gates=complete['case']['checks'],index=case_id)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--home',type=Path,required=True)
    parser.add_argument('--case',type=int,choices=range(1,19),required=True)
    parser.add_argument('--after',required=True,help='approved final handoff printed by the guarded runner')
    parser.add_argument('--output',type=Path,required=True,help='new file outside the scratch home')
    args=parser.parse_args()
    home=args.home
    require(home.is_absolute() and home.resolve(strict=True)==home and home.is_dir() and not home.is_junction(),'scratch root')
    require(not (home/'wireless-reproduction-active.lock').exists(),'an active or unresolved run exists')
    require(home not in args.output.resolve().parents and not args.output.exists(),'refuse overwrite or mutation of scratch bank')
    obj=packet(home,args.case,args.after)
    data=encode(obj)
    require(len(data)<8*1024**2,'witness too large')
    require(not re.search(rb'(?i)(?:[a-z]:[\\/]|checkpoint_root|"token"|"pid"|[/]Users[/])',data),'private field')
    with args.output.open('xb') as f:
        require(f.write(data)==len(data),'short write')
        f.flush()
        os.fsync(f.fileno())
    print('Numerical archive SHA256',sha(data))
