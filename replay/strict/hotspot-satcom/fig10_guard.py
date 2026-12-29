"""Windows supervision protocol for one Figure 10 stage.

Never attach to an existing PID. A fresh invocation needs a separately retained
predecessor digest and a one-stage admission. No paper result is implied by
a successful handoff. The narrow coordinator accepts no command or code from a
checkpoint, the policy, or the worker.
"""
import ast
import copy
import hashlib
import importlib.metadata
import importlib.util
import os
import platform
import re
import shutil
import sys
import time
import uuid
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from bounded_job import (EARLY_FREE, WRITE_STOP, MiB, Slot, emit, encode, local, sha,
                         strict_json, supervise, utc)
from case13_windows import HeldDirectory, HeldFiles
from fig10_independent import (check_close, reference_phases, require, square,
                               validate_scenario, validate_projector, validate_start)
from geometry_authorization import GeometryGate, _unpack
from projector_staging import _input_digest
from twostage_phase_checkpoint import geometry_digest, _unpack_array

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ENTRY = HERE/'run_statistical_final_ieee_defaults.py'
CONFIG = 'statistical_final_ieee_defaults_config.json'
TOL = 1e-12
SCHEMES = ('NoRIS','TwoStage','AO')
GUARD_CODE = ('case13_windows.py','bounded_job.py','fig10_independent.py','fig10_guard.py')
ALLOWED_SOURCES = ('statistical.py','scenario_geometry.py','core.py','termination.py','run_support.py',
       'rgd_numerical_controls.py','rgd_spectral_controls.py','statistical_ensemble.py',
       'run_statistical_final_ieee_defaults.py','final_ieee_scene.py','final_ieee_paths.py',
       'final_ieee_phase_gate.py','final_ieee_numeric_gate.py','final_ieee_exclusive_receipt.py',
       'final_ieee_receipt_values.py','paired_mc_resume.py','twostage_phase_checkpoint.py',
       'ao_phase_checkpoint.py','qt_checkpoint.py','guard_owner.py','failure_evidence.py',
       'geometry_authorization.py','projector_staging.py',
       '../../tools/hotspot-final-ieee-physical-gate-v1/recorded_physical_gate.py',CONFIG)
PACKAGES = ('numpy','scipy','cvxpy','clarabel','scs')
THREAD_KEYS = ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS')
BATCH = 'fig10-guarded-v2'
FOLDER = 'final-IEEE-fig10-3dB-0dB-v1'
PROJ = 'projector-staging-v1'
SNAP = 'guarded-scenario-v1.json'
BOOT = r"""
import json, os, sys, types
raw=sys.stdin.buffer.readline(8193)
if not raw.endswith(b'\n') or len(raw)>8192: raise SystemExit(71)
packet=json.loads(raw)
if packet.get('schema')!='case13-guard-owner-v1' or packet.get('pid')!=os.getpid():raise SystemExit(71)
site,source,out,root,u,beta,tol,clock=sys.argv[1:]
if packet.get('output')!=out or packet.get('checkpoint_root')!=root:raise SystemExit(71)
sys.path[:0]=[source,site]
import guard_owner
mod=types.ModuleType('_case13_guard_owner');mod.owner=packet;mod.notify=True
sys.modules[mod.__name__]=mod
guard_owner.required_owner(out,root)
import runpy
entry=os.path.join(source,'run_statistical_final_ieee_defaults.py')
sys.argv=[entry,'--full-case','--case-u',u,'--case-beta',beta,'--require-guard-owner',
          '--enable-projector-staging','--require-geometry-authorization',
          '--enable-ao-checkpoint','--enable-qt-checkpoint','--phase-squared-tolerance',tol,
          '--guard-start-perf',clock,'--output',out,'--checkpoint-dir',root]
runpy.run_path(entry,run_name='__main__')
"""


def contract_for(scene, hashes):
    x = {'configuration':scene, 'executed_source_hashes':hashes}
    return dict(x,sha256=sha(encode(x)))


def runtime():
    require(sys.flags.isolated and sys.dont_write_bytecode,'use isolated Python with -I -B')
    threads={key:os.environ.get(key) for key in THREAD_KEYS}
    require(set(threads.values())=={'1'},'use single-threaded libraries')
    return dict(python=sys.version, executable=os.path.normcase(sys.executable),
                platform=platform.platform(), machine=platform.machine(),
                packages={key:importlib.metadata.version(key) for key in PACKAGES},threads=threads)


def environment_record(site):
    def identity(p):
        p = Path(p)
        require(p.resolve(strict=True)==p.absolute(),'runtime redirect')
        st=p.stat()
        return [str(p), st.st_size, st.st_mtime_ns, st.st_ino]
    r={'python':identity(sys.executable),'cpu_count':os.cpu_count(),'packages':{}}
    for name in PACKAGES:
        p=Path(importlib.util.find_spec(name).origin)
        if name!='numpy':
            require(site in p.parents,'dependency origin mismatch '+name)
        r['packages'][name]=identity(p)
    return r


def pin_sources(stack):
    files = stack.enter_context(HeldFiles(REPO))
    heads = []
    hashes = {}
    content = {}
    for name in (*ALLOWED_SOURCES,*GUARD_CODE):
        p=Path(os.path.abspath(HERE/name))
        local(p,REPO,already=True)
        require(p.stat().st_nlink==1,'source has multiple links')
        if p.parent not in heads:
            lease = HeldDirectory(REPO,p.parent)
            stack.callback(lease.close)
            heads.append(p.parent)
        raw=files.hold_and_read(p,1024*1024)
        content[name]=raw
        hashes[name]=sha(raw)
    tree=ast.parse(content[ENTRY.name])
    paths=ast.literal_eval(next(n.value for n in tree.body if isinstance(n,ast.Assign)
                           and isinstance(n.targets[0],ast.Name) and n.targets[0].id=='PATHS'))
    require(paths==list(ALLOWED_SOURCES),'unreviewed source set')
    files.assert_open()
    return files, hashes, strict_json(content[CONFIG])


def make_configuration(config,u,beta,rt):
    require(type(u) is int and 1<=u<=6 and type(beta) is int and beta in (0,10,20),
            'unsupported coordinate')
    require(config['scenario_variant']=='final-IEEE-fig10-global-defaults-3dB-0dB-v1','variant')
    p=config['reported']
    t=config['tuned_not_reported']
    for obj, fixed in [(p,{'N':16,'J':16,'M':25,'power_w':100,'kappa_ground_db':0,
                            'nhu_statistical_sinr_db':3,'nhu_sinr_db':3,
                            'ris_hu_distance_m':400,'subsurface_elements':[200,140]}),
                       (t,{'seed':3309957,'ao_max_iterations':200,'qt_max_iterations':200,
                           'rgd_max_iterations':100000,'monte_carlo_realizations':1000,
                           'relative_tolerance':1e-4,'gradient_tolerance':1e-6,'solver':'CLARABEL',
                           'solver_primal_relative_tolerance':1e-5,'qt_bound_tolerance':1e-5})]:
        require(all(encode(obj[k])==encode(v) for k,v in fixed.items()),'unexpected budget or parameters')
    z=copy.deepcopy(config)
    # argparse parses --case-beta as float even for integer-valued dB coordinates.
    z['reported'].update(U=u,K=16-u,kappa_satellite_db=float(beta))
    z['verification_controls']=dict(phase_squared_magnitude_tolerance=TOL,
        tolerance_source='caller_supplied_not_authenticated_as_paper_tolerance',runtime_binding=rt)
    return z


class Archive:
    """Hold all source-independent result bytes from one case across a handoff."""
    def __init__(self, stack, home, case):
        self.stack, self.home, self.case = stack,home,case
        self.files=stack.enter_context(HeldFiles(home))
        self.dirs={}
        self.digests={}
        self.sizes={}
        self.values={}
        self.refresh()

    def hold_dir(self,p):
        if p not in self.dirs:
            local(p,self.home,already=True)
            lease=HeldDirectory(self.home,p)
            self.stack.callback(lease.close)
            self.dirs[p]=lease

    def record(self,p):
        key=p.relative_to(self.case).as_posix()
        if key not in self.digests:
            local(p,self.home,already=True)
            require(p.suffix=='.json' and p.stat().st_nlink==1 and 'failure' not in p.name,
                    'lock, partial, failure or unknown artifact: '+key)
            raw=self.files.hold_and_read(p,8*MiB)
            self.digests[key]=sha(raw)
            self.sizes[key]=len(raw)
            value=strict_json(raw)
            require(type(value) is dict and 'nonfinite_value_encoding' not in value,
                    'invalid checkpoint '+key)
            self.values[key]=value
        return self.values[key]

    def refresh(self):
        seen=set()
        self.hold_dir(self.case)
        for x in self.case.iterdir():
            if x.is_dir():
                require(x.name==PROJ or re.fullmatch(r'(?:NoRIS-start\d-qt|TwoStage-start\d-(?:qt|phase)|AO-start\d-outer)',x.name),
                        'unexpected directory')
                self.hold_dir(x)
                paths=list(x.iterdir())
                require(paths,'empty unverified writer directory')
            else:
                paths=[x]
            for p in paths:
                self.record(p)
                seen.add(p.relative_to(self.case).as_posix())
        require(set(self.digests)==seen,'unexpected checkpoint removal')
        self.assert_live()

    def assert_live(self):
        self.files.assert_open()
        for lease in self.dirs.values():
            lease.assert_open()

    def digest(self):
        return sha(encode(self.digests))


def expected_step(arc, u):
    require('complete-case.json' not in arc.values,'closed case, no new job')
    steps=['scenario']+[f'projector-{i:04d}' for i in range(16-u)]
    stages=[PROJ+'/'+name+'.json' for name in steps]
    present=[p for p in stages if p in arc.values]
    require(present==stages[:len(present)],'gap in projector chain')
    if len(present)<len(stages):
        require(set(arc.values)==set(present),'nonprojector data before complete geometry')
        return steps[len(present)]
    ordered=[f'{name}-start{i}' for name in SCHEMES for i in range(u+1)]
    closed=[s for s in ordered if s+'.json' in arc.values]
    require(closed==ordered[:len(closed)],'start sequence gap')
    step=ordered[len(closed)] if len(closed)<len(ordered) else 'evaluate'
    allowed=closed+([step] if step!='evaluate' else [])
    for key in arc.values:
        if key in stages or key==SNAP:
            continue
        if step=='evaluate' and re.fullmatch(r'mc-after(?:[1-9]00|1000)\.json',key):
            continue
        require(any(key==s+'.json' or key.startswith(s+'-') for s in allowed),
                'out-of-order result '+key)
    return step


def predecessors(arc, home, runs, rt_pin, after, stack):
    if after=='NEW':
        require(not arc.values and not any(runs.iterdir()), 'nonempty case requires its reviewed handoff')
        return None
    require(re.fullmatch('[a-f0-9]{32}:[a-f0-9]{64}',after) is not None, 'supply run ID and digest')
    run_id, expected = after.split(':')
    trace=stack.enter_context(HeldFiles(home))
    last=local(runs/run_id,home,already=True)
    raw=trace.hold_and_read(last/'handoff.json',256*1024)
    require(sha(raw)==expected,'handoff digest mismatch')
    hand=strict_json(raw)
    require(hand['run']==run_id and hand['runtime_and_source']==rt_pin
            and hand['state']==arc.digest() and hand['schema']=='fig10-reviewed-stage-v2',
            'handoff input, runtime, source or case changed')
    t=trace.hold_and_read(last/'terminal.json',256*1024)
    term=strict_json(t)
    require(sha(t)==hand['terminal'] and term['all_job_processes_stopped'] is True
            and term['job_closed'] is True and term['returncode']==75 and term['stop_reason'] is None,
            'previous Job not confirmed stopped with a valid checkpoint')
    require(sha(trace.hold_and_read(last/'out.json',256*1024))==hand['output'],
            'incomplete previous stage receipt')
    for d in runs.iterdir():
        local(d,home,already=True)
        require(d.is_dir() and (d/'released-owner.json').is_file() and (d/'handoff.json').is_file(),
                'interrupted stage, manual review required')
    return hand


class Review:
    def __init__(self, arc, scene, source, step):
        self.arc=arc
        self.u=scene['reported']['U']
        self.k=16-self.u
        self.beta=scene['reported']['kappa_satellite_db']
        self.rt=scene['verification_controls']['runtime_binding']
        self.base=contract_for(scene,source)
        self.stage_ctx=dict(schema='scenario-projector-context-v1', contract=self.base, runtime=self.rt,
                            case_U=self.u,case_beta_db=self.beta,N=16,K=self.k)
        self.stage_hash=sha(encode(self.stage_ctx))
        self.effective=self.gate=None
        self.scene=None
        self.projectors=[]
        self.step=step
        self.order=['Geometry-Projector']
        self.history=[]
        self.notes={}
        self.last_line=None
        if '-start' in step:
            name,i=step.split('-start')
            self.sid=int(i)
            self.order.extend({'NoRIS':['NoRIS-QT'],'TwoStage':['TwoStage','TwoStage-QT'],'AO':['AO']}[name])
        self.read_geometry()

    def read_geometry(self, new_key=None):
        a=self.arc
        skey=PROJ+'/scenario.json'
        if skey not in a.values:
            return
        v=a.values[skey]
        require(v['schema']=='scenario-input-v1' and v['author_geometry_authenticated'] is False
                and encode(v['context'])==encode(self.stage_ctx),'scenario identity')
        self.scene=_unpack(v['scenario'])
        if skey==new_key:
            self.notes['scenario']=validate_scenario(self.scene, v['rng_before'], v['rng_after'],
                                                     self.u,self.beta)
        self.projectors=[]
        prev=a.digests[skey]
        for i in range(self.k):
            key=f'{PROJ}/projector-{i:04d}.json'
            if key not in a.values:
                break
            obs=a.values[key]
            x=self.scene['mean_inputs']
            m=x['nhu_mean'][i].conj()
            var=x['nhu_variance'][i]
            require(obs['schema']=='nhu-projector-v2' and type(obs['index']) is int and obs['index']==i
                    and obs['context_sha256']==self.stage_hash and obs['predecessor_sha256']==prev
                    and obs['input_sha256']==_input_digest(m,var)
                    and obs['scenario_sha256']==a.digests[skey],'projector identity chain')
            matrix=_unpack_array(obs['projector'],(16,16))
            if key==new_key:
                self.notes['projector']=validate_projector(m,var,matrix,obs['diagnostic'])
            self.projectors.append(matrix)
            prev=a.digests[key]

    def propose(self,msg,owner):
        a=self.arc
        require(self.history==['Geometry-Projector'] and self.gate is None and len(self.projectors)==self.k
                and (self.step=='evaluate' or '-start' in self.step),'unexpected geometry request')
        path=a.case/SNAP
        require(Path(msg['snapshot_path'])==path,'snapshot path')
        s=a.record(path)
        saved=a.values[PROJ+'/scenario.json']
        require(s['schema']=='case13-declared-geometry-snapshot-v1'
                and s['author_geometry_authenticated'] is False
                and s['case_U']==self.u and s['case_beta_db']==self.beta
                and encode(s['contract'])==encode(self.base) and s['runtime']==self.rt
                and all(encode(s[k])==encode(saved[k]) for k in ['scenario','rng_before','rng_after']),
                'snapshot declaration mismatch')
        P=_unpack(s['projector'])
        err=check_close(P,square(self.projectors),'projector square',3e-12,0)
        require(np.min(np.linalg.eigvalsh(P))>=-5e-12,'indefinite projector square')
        expected=reference_phases(self.scene['phi0'],self.u)
        phases=_unpack(s['start_phases'])
        check_close(phases,expected,'starts',1e-14,0)
        gate=GeometryGate(path,self.base,self.rt,self.u,self.beta,self.scene,P,phases,
                          s['rng_before'],s['rng_after'],a.digests[SNAP])
        require(msg['manifest']==gate.manifest and msg['manifest_sha256']==gate.manifest_sha and
                msg['snapshot_sha256']==gate.snapshot_sha and msg['case_U']==self.u
                and msg['case_beta_db']==self.beta and msg['contract_sha256']==self.base['sha256'],
                'geometry announcement mismatch')
        binding=dict(snapshot_sha256=gate.snapshot_sha,manifest_sha256=gate.manifest_sha,
                     per_start_geometry_sha256=gate.manifest['per_start_geometry_sha256'])
        newscene=copy.deepcopy(self.base['configuration'])
        newscene['verification_controls']['declared_geometry_binding']=binding
        self.effective=contract_for(newscene,self.base['executed_source_hashes'])
        self.gate=gate
        self.notes['projector_square_error']=err
        return dict(schema='case13-geometry-authorized-v1',token=owner['token'],
                    contract_sha256=self.base['sha256'],case_U=self.u,case_beta_db=self.beta,
                    snapshot_sha256=gate.snapshot_sha,manifest_sha256=gate.manifest_sha)

    def scope(self,scheme):
        if scheme=='Geometry-Projector':
            return PROJ,0,self.stage_hash
        require(self.gate is not None,'geometry authorization first')
        suffix={'NoRIS-QT':'qt','TwoStage':'phase','TwoStage-QT':'qt','AO':'outer'}[scheme]
        parent=None
        sid=self.sid
        name=scheme.split('-')[0]
        geometry=self.gate.manifest['per_start_geometry_sha256'][sid]
        if scheme=='TwoStage-QT':
            a=self.arc
            root=a.case/f'TwoStage-start{sid}-phase'
            a.hold_dir(root)
            for p in root.iterdir():
                a.record(p)
            end=a.record(root/'finished.json')
            phase=self.scope('TwoStage')[2]
            require(sha(encode(end['context']))==phase and end['sequence']>0,'wrong TwoStage parent')
            file=root/f"phase-{end['sequence']:06d}.json"
            key=file.relative_to(a.case).as_posix()
            require(end['last_segment_sha256']==a.digests[key],'phase detached from QT')
            phase_end=_unpack_array(a.values[key]['state']['phi'],(25,))
            geometry=geometry_digest(self.scene['mean_inputs'],self.gate.P,phase_end,1.,100.,sid)
            parent=dict(phase_context_sha256=phase,finished_sha256=a.digests[root.name+'/finished.json'],
                        last_segment_sha256=a.digests[key],sequence=end['sequence'])
        c=dict(contract=self.effective, geometry_sha256=geometry,runtime=self.rt,scheme=name,
               start_id=sid,phi_shape=[25],beam_shape=[16,16])
        if suffix=='phase':
            c.update(iteration_cap=100000)
        elif suffix=='qt':
            c.update(iteration_cap=200, relative_tolerance=1e-4, parent_phase=parent)
        else:
            c.update(ao_iteration_cap=200,rgd_iteration_cap=100000,relative_tolerance=1e-4,
                     gradient_tolerance=1e-6)
        return f'{name}-start{sid}-{suffix}',sid,sha(encode(c))

    def message(self,msg,owner):
        event=msg.get('event')
        if event=='case13-geometry-proposal-v1':
            return self.propose(msg,owner)
        if event=='case13-writer-request-v1':
            require(len(self.history)<len(self.order) and msg['scheme']==self.order[len(self.history)],
                    'out of order writer')
            scheme=msg['scheme']
            folder,sid,ctx=self.scope(scheme)
            lock=self.arc.case/folder/'writer.lock'
            require(Path(msg['lock_path'])==lock and type(msg['start_id']) is int
                    and msg['start_id']==sid and msg['checkpoint_context_sha256']==ctx,
                    'wrong lock, start, or checkpoint context')
            self.arc.hold_dir(lock.parent)
            with HeldFiles(self.arc.home) as hold:
                retained=strict_json(hold.hold_and_read(lock,16384))
                want=dict(schema='case13-writer-lock-v1',owner=owner,scheme=scheme,start_id=sid)
                require(encode(retained)==encode(want) and lock.stat().st_nlink==1,'unknown writer lock')
                self.arc.assert_live()
                hold.assert_open()
            self.history.append(scheme)
            return dict(schema='case13-lock-authorized-v1',token=owner['token'],scheme=scheme,
                        start_id=sid,lock_path=str(lock),checkpoint_context_sha256=ctx)
        require(not event, 'unknown request')
        self.last_line=msg

    def verify(self,run,terminal,old,started):
        require(terminal['all_job_processes_stopped'] and terminal['job_closed']
                and terminal['stop_reason'] is None and terminal['returncode'] in (0,75,1),
                'worker failed or incomplete')
        a=self.arc
        a.refresh()
        extra=set(a.values)-old
        require(extra,'no new checkpoint')
        new_bytes=sum(a.sizes[k] for k in extra)
        require(new_bytes<=8*MiB,'checkpoint budget exceeded')
        out=run/'out.json'
        with HeldFiles(a.home) as held:
            raw=held.hold_and_read(out,8*MiB)
            v=strict_json(raw)
        require(v['full_reproduction_pass'] is False and v['paper_id']=='hotspot-satcom','result scope')
        require(not os.path.lexists(str(out)+'.partial'),'incomplete stage output')
        if terminal['returncode']==75:
            require(v==self.last_line and v['guard_start_perf']==started
                    and v['case_U']==self.u and v['case_beta_db']==self.beta, 'yield identity')
            key=Path(v['checkpoint_path']).relative_to(a.case).as_posix()
            require(key in extra and a.digests[key]==v['checkpoint_sha256'],'checkpoint digest')
            status=v['status']
            if status=='projector_stage_checkpointed':
                idx=None if self.step=='scenario' else len(self.projectors)
                require(self.history==['Geometry-Projector'] and extra=={PROJ+'/'+self.step+'.json'}
                        and v['checkpoint_context_sha256']==self.stage_hash and v['projector_index']==idx
                        and v['stage_kind']==('scenario' if idx is None else 'projector'),
                        'invalid projector yield')
                self.read_geometry(key)
            elif status=='start_saved':
                require(self.gate is not None and self.history==self.order
                        and key==self.step+'.json' and v['scheme']+'-start'+str(v['start_id'])==self.step
                        and v['checkpoint_context_sha256']==self.effective['sha256']
                        and encode(a.values[key]['contract'])==encode(self.effective),'invalid start yield')
                self.notes['start']=validate_start(self.scene['mean_inputs'],a.values[key]['actual_start'],
                                                  v['scheme'],v['start_id'],self.gate.phases)
                self.notes['checks']=a.values[key]['actual_start']['checks']
            elif status=='checkpoint_yielded':
                require(self.gate is not None and self.history and
                        self.step==v['scheme']+'-start'+str(v['start_id']),'wrong partial start')
                folder,sid,ctx=self.scope(self.history[-1])
                require(Path(key).parent.name==folder and sid==v['start_id'] and
                        v['checkpoint_context_sha256']==ctx,'wrong phase identity')
                self.notes['iteration']=v['accepted_iteration']
            else:
                raise ValueError('unknown checkpoint status')
            if '-start' in self.step:
                check_start_chain(self,extra)
            nxt=expected_step(a,self.u)
        else:
            require(self.step=='evaluate' and self.gate is not None and self.history==self.order,
                    'premature final stage')
            require(v.get('cases')==[a.values['complete-case.json']['case']] and
                    v['source_unchanged_during_run'] and v['runtime_unchanged_during_run']
                    and v['executed_source_hashes']==self.base['executed_source_hashes']
                    and v['runtime_binding']==self.rt and v['reference_ordinates_used'] is False
                    and v['algorithm']=='corrected_QT_erratum_NOT_original_printed_invalid_SOC','final scope')
            require((terminal['returncode']==0)==all(v['checks'].values()), 'inconsistent result code')
            allowed={'complete-case.json'}|{f'mc-after{i}.json' for i in range(100,1001,100)}
            require(extra==allowed and all(encode(a.values[k]['contract'])==encode(self.effective)
                                          for k in extra),'missing or unbound MC segment')
            self.notes['checks']=v['checks']
            self.notes['rates']=validate_mc(a,v['cases'][0],self.u)
            nxt='closed'
        return dict(output=sha(raw),next_step=nxt,new_files=len(extra),checkpoint_bytes=new_bytes,
                    checks=self.notes,approved_writer_order=self.history)



def check_start_chain(review, extra):
    """Re-parse an entire per-start journal, including all accepted event links."""
    from twostage_phase_checkpoint import preflight_existing_phase
    from qt_checkpoint import preflight_existing_qt, parent_phase_identity
    from ao_phase_checkpoint import preflight_existing_ao
    a=review.arc
    sid=review.sid
    folder=review.step
    allowed={review.scope(s)[0] for s in review.history[1:]}
    for name in extra:
        if name not in (SNAP,folder+'.json'):
            require(name.split('/')[0] in allowed,'unrequested write')
    for scheme in review.history[1:]:
        sub,_,ctx=review.scope(scheme)
        root=a.case/sub
        args=(root,review.effective,review.rt,sid,(25,),(16,16))
        first='initial.json' if scheme=='TwoStage' else 'event-00000001.json'
        init=a.values[sub+'/'+first]
        bound=init['context'] if scheme=='TwoStage' else init['payload']['context']
        require(sha(encode(bound))==ctx,'unexpected initial geometry')
        if scheme=='TwoStage':
            preflight_existing_phase(*args,100000)
        elif scheme=='AO':
            preflight_existing_ao(*args,200,100000,1e-4,1e-6,enabled=True)
        else:
            parent=None
            if scheme=='TwoStage-QT':
                parent=parent_phase_identity(a.case/(folder+'-phase')/'finished.json')
            preflight_existing_qt(*args,200,1e-4,enabled=True,scheme=scheme[:-3],parent_phase=parent)


def validate_mc(archive, case, u):
    checks={}
    schemes=case['schemes']
    require(set(schemes)==set(SCHEMES),'missing scheme')
    for name,item in schemes.items():
        starts=[archive.values[f'{name}-start{s}.json']['actual_start'] for s in range(u+1)]
        require(item['all_start_records']==starts,'retained start changed')
        accepted=[r for r in starts if r['executed'] and all(v is True for v in r['checks'].values())]
        selected=max(accepted,key=lambda r:(r['evaluation']['hu_sum_rate'],-r['start_id']),default=None)
        require(item['ensemble']['selected_start_id']==(selected['start_id'] if selected else None),
                'wrong selection')
        if selected is None:
            require('independent_MC' not in item and not all(case['checks'].values()),'survivor bias')
            checks[name]=None
            continue
        stats=item['independent_MC']
        values=stats['hu_rate_samples']
        require(len(values)==stats['count']==1000 and np.all(np.isfinite(values)), 'MC coverage')
        for i in range(100,1001,100):
            x=archive.values[f'mc-after{i}.json']['actual_mc']
            require(x['next_draw']==i and x['budget']==1000 and x['samples'][name]==values[:i],
                    'missing or inconsistent MC prefix')
        check_close(stats['exact_ergodic_sum_rate_estimate'], np.mean(values),'MC mean')
        check_close(stats['standard_error'],np.std(values,ddof=1)/np.sqrt(1000.),'MC SE')
        checks[name]=dict(draws=len(values),selected_start=selected['start_id'],
                          rate=stats['exact_ergodic_sum_rate_estimate'],se=stats['standard_error'])
    return checks


def context(stack,home,site,u,beta):
    files, hashes, config=pin_sources(stack)
    rt=runtime()
    env=environment_record(site)
    scene=make_configuration(config,u,beta,rt)
    binding=dict(runtime=rt,environment=env,source=hashes,home=str(home),coordinate=[u,beta],
                 phase_squared_tolerance=TOL,entry='case13-guard-v2')
    pin=sha(encode(binding))
    return files, hashes, scene, binding, pin


def execute(home,site,u,beta,step,after,expected_pin,admit):
    """A new fixed job for one approved step. No automatic next-stage launch."""
    require(os.name=='nt' and sys.version_info>=(3,12),'tested on Windows Python 3.12+')
    require(Path(os.environ['WIRELESS_REPRO_DATA_HOME'])==home,'wrong volume')
    require(home.is_absolute() and home.resolve(strict=True)==home
            and site.resolve(strict=True)==site,'root redirect')
    require(shutil.disk_usage(home).free>EARLY_FREE+WRITE_STOP,'insufficient free space')
    with ExitStack() as stack:
        files,hashes,scene,binding,pin=context(stack,home,site,u,beta)
        require(pin==expected_pin,'reviewed source/runtime manifest required')
        top=local(home/'hotspot-final-ieee-v1',home)
        tag=f'U{u}-beta{beta}'
        if top.exists():
            for candidate in top.iterdir():
                if candidate.name not in (BATCH,'synthetic-checkpoints') and not candidate.name.startswith('synthetic-'):
                    raise ValueError('another final-IEEE location needs review')
        root=top/BATCH
        case=root/FOLDER/tag
        runs=root/'history'/tag
        for d in (top,root,root/FOLDER,case,root/'history',runs):
            local(d,home)
            d.mkdir(exist_ok=True)
            lease=HeldDirectory(home,d)
            stack.callback(lease.close)
        a=Archive(stack,home,case)
        predecessors(a,home,runs,pin,after,stack)
        require(expected_step(a,u)==step,'wrong stage, no launch')
        review=Review(a,scene,{k:hashes[k] for k in ALLOWED_SOURCES},step)
        old=set(a.values)
        digest=a.digest()
        jobid=uuid.uuid4().hex
        task=dict(step=step,after=after,coordinate=[u,beta],case=str(case),state=digest,
                  runtime_and_source=pin,contract=review.base['sha256'],run=jobid)
        run=runs/jobid
        # Acquire the common lock before the run directory can be used.
        # The admission callback must fail closed and is never read from the worker.
        permit=admit(task,binding,stack)
        require(permit.get('stage')==task and permit.get('one_shot') is True,'no matching workflow admission')
        run.mkdir()
        slot=Slot(home,run,task)
        stack.callback(slot.retain)
        try:
            a.refresh()
            require(a.digest()==digest and expected_step(a,u)==step,'case advanced while waiting')
            require(set(x.name for x in runs.iterdir() if not (x/'released-owner.json').exists())=={jobid},
                    'another unfinished run')
            files.assert_open()
            emit(run/'admission.json',permit)
            started=time.perf_counter()
            command=[sys.executable,'-I','-B','-X','utf8','-c',BOOT,str(site),str(HERE),str(run/'out.json'),
                     str(root),str(u),str(beta),str(TOL),repr(started)]
            terminal=supervise(slot,command,task['contract'],root,on_message=review.message,
                               started=started,extra={'WIRELESS_REPRO_DATA_HOME':str(home)})
            files.assert_open()
            require(environment_record(site)==binding['environment'] and runtime()==binding['runtime'],
                    'runtime changed in flight')
            verified=review.verify(run,terminal,old,started)
            hand=dict(schema='fig10-reviewed-stage-v2',run=jobid,stage=step,predecessor=after,
                      state=a.digest(),runtime_and_source=pin,all_files=len(a.values),
                      terminal=sha((run/'terminal.json').read_bytes()),paper_pass=False,
                      completed=utc(),**verified)
            rawsha=emit(run/'handoff.json',hand)
            a.assert_live()
            slot.release(terminal,{0,75,1},True)
            return dict(step=step,next_step=hand['next_step'],after=jobid+':'+rawsha,
                        seconds=round(terminal['elapsed'],3),job_bytes=terminal['max_write_bytes'],
                        files_added=hand['new_files'],checked=review.notes)
        except BaseException as exc:
            emit(run/'review-failure.json',dict(error=repr(exc)[:2048],time=utc(),state_before=digest,
                 last_trusted_predecessor=after,paper_pass=False,token_reusable=False,
                 last_protocol_message=repr(review.last_line)[:2048],worker_scopes=review.history))
            raise

