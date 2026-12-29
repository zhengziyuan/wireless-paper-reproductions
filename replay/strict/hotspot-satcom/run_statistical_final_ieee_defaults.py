"""Final-IEEE global-default variant; publisher model/figure remains unverified.

All source dimensions, constraints, stopping tolerances and algorithm directions
are retained. Old capped/single-start/incorrect-geometry checkpoints cannot enter.
"""
import argparse
import copy
import hashlib
import json
import math
import sys
import time
from pathlib import Path
import numpy as np
# Python isolated mode removes the entry directory from sys.path.  The task
# guard binds these local source files before a real execution.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scenario_geometry import sample_scenario
from final_ieee_scene import scene_from_config
from final_ieee_paths import within_data_root, require_new_receipt, require_no_partial
from final_ieee_phase_gate import gate_start, validate_tolerance
from final_ieee_numeric_gate import gate_numerical_start, noise_is_valid
from final_ieee_exclusive_receipt import save_receipt_exclusive
from final_ieee_receipt_values import receipt_envelope
from twostage_phase_checkpoint import (TwoStagePhaseStore,geometry_digest,runtime_binding,
                                        PhaseCheckpointYield,PhaseStorageFailure,PhaseDeadlineBeforeInitialization,preflight_existing_phase)
from ao_phase_checkpoint import AOCheckpointStore,preflight_existing_ao
from qt_checkpoint import QTCheckpointStore,preflight_existing_qt,parent_phase_identity
from guard_owner import required_owner
from geometry_authorization import create_snapshot,load_snapshot,_pack as pack_geometry_value
from projector_staging import ProjectorStageStore,ProjectorStageYield,ProjectorStageDeadline,advance_projector_stage
from failure_evidence import save_failure as save_failure_evidence
from statistical_ensemble import designs,GATES
from run_support import source_hashes,unchanged,numerical_json,checkpoint_contract,load_checkpoint

PATHS=['statistical.py','scenario_geometry.py','core.py','termination.py','run_support.py',
       'rgd_numerical_controls.py','rgd_spectral_controls.py','statistical_ensemble.py',
       'run_statistical_final_ieee_defaults.py','final_ieee_scene.py','final_ieee_paths.py',
       'final_ieee_phase_gate.py','final_ieee_numeric_gate.py','final_ieee_exclusive_receipt.py','final_ieee_receipt_values.py',
       'paired_mc_resume.py','twostage_phase_checkpoint.py','ao_phase_checkpoint.py','qt_checkpoint.py','guard_owner.py','failure_evidence.py','geometry_authorization.py','projector_staging.py',
       '../../tools/hotspot-final-ieee-physical-gate-v1/recorded_physical_gate.py',
       'statistical_final_ieee_defaults_config.json']


class StartSaved(BaseException):
    def __init__(self, scheme, start_id, path, contract):
        self.scheme, self.start_id = scheme, start_id
        self.path, self.contract = path, contract


def save_checked_receipt(path,value):
    save_receipt_exclusive(path,receipt_envelope(value,default=numerical_json))


def reject_failed_nonfinite_checkpoint(receipt):
    if receipt is not None and 'nonfinite_value_encoding' in receipt:
        raise RuntimeError('Nonfinite failed checkpoint is retained for review and cannot be resumed as a valid checkpoint')
    return receipt


def run(config,full,checkpoint_dir=None,*,phase_squared_tolerance,batch_started_perf=None,enable_ao_checkpoint=False,guard_owner=None,enable_qt_checkpoint=False,enable_geometry_authorization=False,enable_projector_staging=False):
    phase_squared_tolerance=validate_tolerance(phase_squared_tolerance)
    if type(enable_ao_checkpoint) is not bool:raise ValueError('AO checkpoint mode must be explicitly boolean')
    if type(enable_qt_checkpoint) is not bool:raise ValueError('QT checkpoint mode must be explicitly boolean')
    if type(enable_geometry_authorization) is not bool:raise ValueError('geometry authorization mode must be explicitly boolean')
    if type(enable_projector_staging) is not bool:raise ValueError('projector staging mode must be explicitly boolean')
    if enable_geometry_authorization and guard_owner is None:raise ValueError('geometry authorization requires the guard owner handshake')
    if enable_projector_staging and not enable_geometry_authorization:raise ValueError('projector staging requires independent geometry authorization')
    if enable_projector_staging and not (enable_qt_checkpoint and enable_ao_checkpoint):
        raise ValueError('projector staging requires guarded QT and AO checkpoint modes')
    begin=time.perf_counter()
    if batch_started_perf is None:batch_started_perf=begin  # synthetic direct-call compatibility only
    if (type(batch_started_perf) not in (int,float) or not math.isfinite(batch_started_perf) or
            batch_started_perf>begin):
        raise ValueError('guard start must be a finite, non-future perf_counter value')
    hashes=source_hashes(PATHS);execution_runtime=runtime_binding();cases=[];phase_batch_budget={'written':0}
    def unchanged_environment():
        return unchanged(hashes) and runtime_binding()==execution_runtime
    if checkpoint_dir is not None:checkpoint_dir=within_data_root(checkpoint_dir)
    if guard_owner is not None and full:raise ValueError('guard owner is bound to one case, not a full grid')
    grid=[(u,b) for b in (0,10,20) for u in range(1,7)] if full else [(config['reported']['U'],config['reported']['kappa_satellite_db'])]
    for u,b in grid:
        scene=scene_from_config(config,u,b)
        scene['verification_controls']={'phase_squared_magnitude_tolerance':phase_squared_tolerance,
            'tolerance_source':'caller_supplied_not_authenticated_as_paper_tolerance',
            'runtime_binding':execution_runtime}
        contract=checkpoint_contract(scene,hashes)
        if guard_owner is not None and guard_owner['contract_sha256']!=contract['sha256']:
            raise PhaseStorageFailure('guard owner contract mismatch')
        folder=None if checkpoint_dir is None else Path(checkpoint_dir)/'final-IEEE-fig10-3dB-0dB-v1'/f'U{u}-beta{b:g}'
        if folder is not None:
            for name in ('NoRIS','TwoStage','AO'):
                for start_id in range(u+1):
                    failure=folder/f'{name}-start{start_id}-failure.json'
                    partial=failure.with_name(failure.name+'.partial')
                    if failure.exists() or failure.is_symlink() or partial.exists() or partial.is_symlink():
                        raise PhaseStorageFailure('retained solver failure evidence requires review: '+str(failure))
        geometry_gate=None;f=None
        snapshot_path=None if folder is None else folder/'guarded-scenario-v1.json'
        stage_path=None if folder is None else folder/'projector-staging-v1'
        if not enable_projector_staging and stage_path is not None and (stage_path.exists() or stage_path.is_symlink()):
            raise PhaseStorageFailure('retained projector staging requires its guarded recovery mode')
        snapshot_partial=None if snapshot_path is None else snapshot_path.with_name(snapshot_path.name+'.partial')
        has_snapshot=bool(snapshot_path is not None and (snapshot_path.exists() or snapshot_path.is_symlink() or
                          snapshot_partial.exists() or snapshot_partial.is_symlink()))
        if has_snapshot and not enable_geometry_authorization:
            raise PhaseStorageFailure('retained declared geometry requires independent guard authorization')
        if enable_geometry_authorization:
            if snapshot_path is None:raise ValueError('geometry authorization requires a checkpoint directory')
            if has_snapshot and enable_projector_staging and not (stage_path.exists() or stage_path.is_symlink()):
                raise PhaseStorageFailure('retained geometry snapshot is missing its projector stage chain')
            if not has_snapshot:
                # Never attach a newly generated geometry to preexisting results.
                known=[folder/'complete-case.json',folder/'scenario-noise-failure.json']
                for name in ('NoRIS','TwoStage','AO'):
                    for start_id in range(u+1):known.append(folder/f'{name}-start{start_id}.json')
                for start_id in range(u+1):
                    known.extend([folder/f'TwoStage-start{start_id}-phase',folder/f'AO-start{start_id}-outer',
                                  folder/f'NoRIS-start{start_id}-qt',folder/f'TwoStage-start{start_id}-qt'])
                budget=scene['tuned_not_reported']['monte_carlo_realizations']
                known.extend(folder/f'mc-after{count}.json' for count in range(100,budget+1,100))
                if budget%100:known.append(folder/f'mc-after{budget}.json')
                if any(p.exists() or p.is_symlink() or p.with_name(p.name+'.partial').exists() or
                       p.with_name(p.name+'.partial').is_symlink() for p in known):
                    raise PhaseStorageFailure('retained results lack the authorized geometry snapshot; refusing to mix')
            staged=None
            if enable_projector_staging:
                stage=ProjectorStageStore(stage_path,contract,execution_runtime,u,b,scene['reported']['N'],scene['reported']['K'],
                    budget=phase_batch_budget,source_check=lambda:unchanged_environment() and checkpoint_contract(scene,hashes)==contract,
                    guard_owner=guard_owner)
                def sample_for_stage():
                    rng=np.random.default_rng(scene['tuned_not_reported']['seed'])
                    before=copy.deepcopy(rng.bit_generator.state);value=sample_scenario(scene,rng)
                    if not isinstance(value,dict) or noise_is_valid(value.get('noise')) is not True:
                        observed=value.get('noise') if isinstance(value,dict) else None
                        save_checked_receipt(require_new_receipt(folder/'scenario-noise-failure.json'),
                            {'contract':contract,'case_U':u,'beta_db':b,'stage':'scenario_noise_preflight',
                             'failure':'missing_invalid_nonfinite_or_nonpositive_noise','observed_noise':observed,
                             'optimizer_started':False,'eligible_as_valid_checkpoint':False})
                        raise PhaseStorageFailure('invalid staged scenario noise retained before projector calculation')
                    return value,before,copy.deepcopy(rng.bit_generator.state)
                try:
                    staged=advance_projector_stage(stage,sample_for_stage,deadline=lambda:time.perf_counter()-batch_started_perf>=450)
                except (ProjectorStageYield,ProjectorStageDeadline) as event:
                    event.case_u=u;event.case_beta=b
                    raise
            if has_snapshot:
                geometry_gate=load_snapshot(snapshot_path,contract,execution_runtime,u,b);f=geometry_gate.f
                if staged is not None and (pack_geometry_value(staged['f'])!=pack_geometry_value(f) or
                        pack_geometry_value(staged['P'])!=pack_geometry_value(geometry_gate.P) or
                        staged['rng_before']!=geometry_gate.rng_before or staged['rng_after']!=geometry_gate.rng_after):
                    raise PhaseStorageFailure('staged scenario or projector differs from retained geometry snapshot')
            else:
                if staged is not None:
                    f=staged['f'];rng_before=staged['rng_before'];rng_after=staged['rng_after'];P=staged['P']
                else:
                    rng=np.random.default_rng(scene['tuned_not_reported']['seed'])
                    rng_before=copy.deepcopy(rng.bit_generator.state);f=sample_scenario(scene,rng)
                    rng_after=copy.deepcopy(rng.bit_generator.state)
                if not isinstance(f,dict) or noise_is_valid(f.get('noise')) is not True:
                    observed=f.get('noise') if isinstance(f,dict) else None
                    save_checked_receipt(require_new_receipt(folder/'scenario-noise-failure.json'),
                        {'contract':contract,'case_U':u,'beta_db':b,'stage':'scenario_noise_preflight',
                         'failure':'missing_invalid_nonfinite_or_nonpositive_noise','observed_noise':observed,
                         'optimizer_started':False,'eligible_as_valid_checkpoint':False})
                    raise PhaseStorageFailure('invalid scenario noise retained before declared-geometry snapshot')
                from statistical_ensemble import expected_projector_square,start_phases
                if staged is None:
                    if time.perf_counter()-batch_started_perf>=450:raise PhaseStorageFailure('soft deadline before declared-geometry projector calculation')
                    P=expected_projector_square(f['mean_inputs'])
                phases=start_phases(f['phi0'],scene['tuned_not_reported']['seed'],u)
                geometry_gate=create_snapshot(require_new_receipt(snapshot_path),contract,execution_runtime,u,b,
                                              f,P,phases,rng_before,rng_after,phase_batch_budget)
            if not isinstance(f,dict) or noise_is_valid(f.get('noise')) is not True:
                raise PhaseStorageFailure('invalid retained declared-geometry scenario noise')
            geometry_gate.request_authorization(guard_owner)
            scene['verification_controls']['declared_geometry_binding']={
                'snapshot_sha256':geometry_gate.snapshot_sha,'manifest_sha256':geometry_gate.manifest_sha,
                'per_start_geometry_sha256':list(geometry_gate.manifest['per_start_geometry_sha256'])}
            contract=checkpoint_contract(scene,hashes)
            geometry_gate.context_check=lambda:unchanged_environment() and checkpoint_contract(scene,hashes)==contract
            geometry_gate.check()
        path=None if folder is None else folder/'complete-case.json'
        cached=None if path is None else reject_failed_nonfinite_checkpoint(load_checkpoint(require_no_partial(path),contract))
        if cached is not None:cases.append(cached['case']);continue
        preloaded_starts={}
        if folder is not None:
            # Inspect only the fixed declared start set. A stale contract or
            # partial is rejected before deterministic scenario generation.
            for name in ('NoRIS','TwoStage','AO'):
                for start_id in range(u+1):
                    receipt=reject_failed_nonfinite_checkpoint(load_checkpoint(
                        require_no_partial(folder/f'{name}-start{start_id}.json'),contract))
                    if receipt is not None:preloaded_starts[(name,start_id)]=receipt
        def load_start(name,start_id):
            if folder is None:return None
            receipt=preloaded_starts.get((name,start_id))
            if receipt is None:return None
            phased=gate_start(receipt['actual_start'],name,start_id,phase_squared_tolerance)
            return gate_numerical_start(phased,noise=f['noise'],n=scene['reported']['N'],j=scene['reported']['J'])
        def save_start(name,start_id,record):
            if not unchanged_environment():raise RuntimeError('Executed numerical sources or runtime changed during a declared start')
            gated=gate_start(record,name,start_id,phase_squared_tolerance)
            gated=gate_numerical_start(gated,noise=f['noise'],n=scene['reported']['N'],j=scene['reported']['J'])
            record.clear();record.update(gated)
            if folder is not None:
                saved_path = require_new_receipt(folder/f'{name}-start{start_id}.json')
                save_checked_receipt(saved_path,{'contract':contract,'actual_start':record})
                if guard_owner is not None and enable_projector_staging:
                    # End this Job at one complete declared start, even for a negative result.
                    raise StartSaved(name, start_id, saved_path, contract['sha256'])
        def load_mc():
            if folder is None:return None
            latest=None;gap=False;budget=scene['tuned_not_reported']['monte_carlo_realizations']
            counts=list(range(100,budget+1,100))
            if budget % 100:counts.append(budget)
            for count in counts:
                receipt_path=require_no_partial(folder/f'mc-after{count}.json')
                receipt=reject_failed_nonfinite_checkpoint(load_checkpoint(receipt_path,contract))
                if receipt is None:gap=True;continue
                if gap:raise RuntimeError('Monte Carlo checkpoint sequence has a missing predecessor')
                snapshot=receipt.get('actual_mc')
                if not isinstance(snapshot,dict) or snapshot.get('next_draw')!=count:
                    raise RuntimeError('Monte Carlo checkpoint draw count mismatch')
                latest=snapshot
            return latest
        def save_mc(count,snapshot):
            if not unchanged_environment():raise RuntimeError('Executed numerical sources or runtime changed during Monte Carlo')
            if geometry_gate is not None:geometry_gate.check()
            if folder is not None:
                save_checked_receipt(require_new_receipt(folder/f'mc-after{count}.json'),
                                     {'contract':contract,'actual_mc':snapshot})
        def save_solver_failure(name,start_id,error,observed):
            if folder is None:raise PhaseStorageFailure('failure evidence requires a local checkpoint directory')
            failure=folder/f'{name}-start{start_id}-failure.json'
            try:
                result=save_failure_evidence(require_new_receipt(failure),
                       {'contract':contract,'scheme':name,'start_id':start_id},'solver',error,observed,phase_batch_budget)
            except Exception as evidence_error:
                raise PhaseStorageFailure('solver failure evidence could not be retained') from evidence_error
            if not result['complete_observation']:
                raise PhaseStorageFailure('solver failure evidence incomplete; see '+str(failure))
        def phase_store_factory(start_id,phi,P):
            if folder is None:raise RuntimeError('TwoStage phase persistence requires a local checkpoint directory')
            if not unchanged_environment():raise RuntimeError('Executed numerical sources or runtime changed before phase checkpoint')
            if geometry_gate is not None:geometry_gate.check_start(start_id,phi,P)
            geometry=geometry_digest(f['mean_inputs'],P,phi,f['noise'],f['power'],start_id)
            return TwoStagePhaseStore(folder/f'TwoStage-start{start_id}-phase',contract,geometry,
                execution_runtime,start_id,np.asarray(phi).shape,(scene['reported']['N'],scene['reported']['J']),
                scene['tuned_not_reported']['rgd_max_iterations'],batch_budget=phase_batch_budget,
                source_check=unchanged_environment,guard_owner=guard_owner)
        def ao_store_factory(start_id,phi,P):
            if folder is None:raise RuntimeError('AO persistence requires a local checkpoint directory')
            if not unchanged_environment():raise RuntimeError('Executed numerical sources or runtime changed before AO checkpoint')
            if geometry_gate is not None:geometry_gate.check_start(start_id,phi,P)
            geometry=geometry_digest(f['mean_inputs'],P,phi,f['noise'],f['power'],start_id)
            t=scene['tuned_not_reported']
            return AOCheckpointStore(folder/f'AO-start{start_id}-outer',contract,geometry,
                execution_runtime,start_id,np.asarray(phi).shape,(scene['reported']['N'],scene['reported']['J']),
                t['ao_max_iterations'],t['rgd_max_iterations'],t['relative_tolerance'],t['gradient_tolerance'],
                batch_budget=phase_batch_budget,source_check=unchanged_environment,guard_owner=guard_owner)
        def qt_store_factory(start_id,phi,P,*,scheme='NoRIS',parent_phase=None):
            if folder is None:raise RuntimeError('QT persistence requires a local checkpoint directory')
            if not unchanged_environment():raise RuntimeError('Executed numerical sources or runtime changed before QT checkpoint')
            if geometry_gate is not None:
                if scheme=='TwoStage':geometry_gate.check_projector(P)
                else:geometry_gate.check_start(start_id,phi,P)
            geometry=geometry_digest(f['mean_inputs'],P,phi,f['noise'],f['power'],start_id)
            t=scene['tuned_not_reported']
            return QTCheckpointStore(folder/f'{scheme}-start{start_id}-qt',contract,geometry,execution_runtime,start_id,
                np.asarray(phi).shape,(scene['reported']['N'],scene['reported']['J']),
                t['qt_max_iterations'],t['relative_tolerance'],batch_budget=phase_batch_budget,
                source_check=unchanged_environment,guard_owner=guard_owner,scheme=scheme,parent_phase=parent_phase)
        # Validate the fixed MC checkpoint chain before scenario generation.
        retained_mc=load_mc()
        if folder is not None:
            try:
                for start_id in range(u+1):
                    preflight_existing_phase(folder/f'TwoStage-start{start_id}-phase',contract,
                        execution_runtime,start_id,(scene['reported']['M'],),
                        (scene['reported']['N'],scene['reported']['J']),
                        scene['tuned_not_reported']['rgd_max_iterations'])
                    t=scene['tuned_not_reported']
                    preflight_existing_ao(folder/f'AO-start{start_id}-outer',contract,execution_runtime,
                        start_id,(scene['reported']['M'],),(scene['reported']['N'],scene['reported']['J']),
                        t['ao_max_iterations'],t['rgd_max_iterations'],t['relative_tolerance'],t['gradient_tolerance'],
                        enabled=enable_ao_checkpoint)
                    preflight_existing_qt(folder/f'NoRIS-start{start_id}-qt',contract,execution_runtime,
                        start_id,(scene['reported']['M'],),(scene['reported']['N'],scene['reported']['J']),
                        t['qt_max_iterations'],t['relative_tolerance'],enabled=enable_qt_checkpoint)
                    two_qt=folder/f'TwoStage-start{start_id}-qt'
                    if two_qt.exists() or two_qt.is_symlink():
                        parent=parent_phase_identity(folder/f'TwoStage-start{start_id}-phase'/'finished.json')
                        preflight_existing_qt(two_qt,contract,execution_runtime,
                            start_id,(scene['reported']['M'],),(scene['reported']['N'],scene['reported']['J']),
                            t['qt_max_iterations'],t['relative_tolerance'],enabled=enable_qt_checkpoint,
                            scheme='TwoStage',parent_phase=parent)
            except Exception as error:
                raise PhaseStorageFailure('phase checkpoint chain preflight failed') from error
        if not enable_geometry_authorization:
            f=sample_scenario(scene,np.random.default_rng(scene['tuned_not_reported']['seed']))
        if not isinstance(f,dict) or noise_is_valid(f.get('noise')) is not True:
            observed_noise=f.get('noise') if isinstance(f,dict) else None
            if not unchanged_environment():raise RuntimeError('Executed numerical sources or runtime changed before scenario-noise failure receipt')
            if folder is not None:
                failure_path=require_new_receipt(folder/'scenario-noise-failure.json')
                save_checked_receipt(failure_path,{'contract':contract,'case_U':u,'beta_db':b,
                    'stage':'scenario_noise_preflight','failure':'missing_invalid_nonfinite_or_nonpositive_noise',
                    'scenario_was_mapping':isinstance(f,dict),'observed_noise':observed_noise,
                    'optimizer_started':False,'eligible_as_valid_checkpoint':False})
                retention=f'failure receipt={failure_path}'
            else:
                retention='no checkpoint directory: an external guard must retain this failure'
            raise ValueError(f'Scenario noise must be finite, positive and explicitly present before running a solver; observed={observed_noise!r}; {retention}')
        try:
            value=designs(scene,f,load_start,save_start,lambda message:print(json.dumps({'case_U':u,'beta_db':b,'actual_start_completed':message}),flush=True),load_mc=lambda:retained_mc,save_mc=save_mc,
                          phase_store_factory=None if folder is None else phase_store_factory,
                          phase_due=lambda:time.perf_counter()-batch_started_perf>=450,
                          ao_store_factory=ao_store_factory if enable_ao_checkpoint else None,
                          save_failure=save_solver_failure if folder is not None else None,
                          qt_store_factory=qt_store_factory if enable_qt_checkpoint else None,
                          geometry_gate=geometry_gate)
        except (PhaseCheckpointYield,PhaseDeadlineBeforeInitialization) as event:
            event.case_u=u;event.case_beta=b
            raise
        value.update(U=u,kappa_satellite_db=b,status='executed')
        if not unchanged_environment():raise RuntimeError('Executed numerical sources or runtime changed; refusing a mixed-source case')
        if path is not None:save_checked_receipt(require_new_receipt(path),{'contract':contract,'case':value})
        cases.append(value);print(json.dumps({'case_completed':{'U':u,'beta_db':b},'checks':value['checks'],'elapsed_seconds':time.perf_counter()-begin}),flush=True)
    return {'paper_id':'hotspot-satcom','algorithm':'corrected_QT_erratum_NOT_original_printed_invalid_SOC',
        'scope':'final_IEEE_global_defaults_all18_unverified_model_and_reference' if full else 'final_IEEE_global_defaults_single_case_unverified_model_and_reference',
        'source_settings':{'ground_rician_db':0,'nhu_average_sinr_db':3,'source':'final_IEEE_Section_VI_global_defaults_no_Fig10_override_found'},
        'configuration':config,'cases':cases,'checks':{k:all(c['checks'][k] for c in cases) for k in GATES},
        'elapsed_seconds':time.perf_counter()-begin,'geometry_contract':config['geometry_contract'],
        'historical_author_coordinates_recovered':False,'full_reproduction_pass':False,
        'original_printed_algorithm_reproduction_pass':False,'publisher_version_and_original_curve_agreement_verified':False,
        'executed_source_hashes':hashes,'source_unchanged_during_run':unchanged(hashes),
        'runtime_binding':execution_runtime,'runtime_unchanged_during_run':runtime_binding()==execution_runtime,
        'all_declared_starts_required_for_certification':True,'reference_ordinates_used':False,
        'phase_squared_magnitude_tolerance':phase_squared_tolerance,
        'phase_tolerance_authenticated_as_paper_parameter':False,
        'phase_gate_independently_verifies_power_or_sinr':False,
        'phase_gate_affects_start_selection_and_subsequent_monte_carlo':True,
        'phase_filtered_selection_is_not_authenticated_as_original_author_policy':True}


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--full',action='store_true');parser.add_argument('--full-case',action='store_true')
    parser.add_argument('--case-u',type=int);parser.add_argument('--case-beta',type=float);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--phase-squared-tolerance',type=float,required=True,
                        help='Caller-supplied numerical tolerance for |Re(phi)^2+Im(phi)^2-1|; not a paper parameter')
    parser.add_argument('--guard-start-perf',type=float,required=True,
                        help='perf_counter value captured by the reviewed external guard before spawning this process')
    parser.add_argument('--enable-ao-checkpoint',action='store_true',
                        help='Candidate AO recovery; use only with an independently reviewed AO-aware guard')
    parser.add_argument('--enable-qt-checkpoint',action='store_true',
                        help='Candidate NoRIS/TwoStage QT recovery; requires an independently reviewed QT-aware guard')
    parser.add_argument('--require-guard-owner',action='store_true',
                        help='Require the external guard bootstrap owner handshake')
    parser.add_argument('--require-geometry-authorization',action='store_true',
                        help='Candidate declared-geometry snapshot and independent guard authorization')
    parser.add_argument('--enable-projector-staging',action='store_true',
                        help='Candidate guarded per-NHU projector staging')
    parser.add_argument('--checkpoint-dir',type=Path,required=True,
                        help='Required local checkpoint directory; does not replace an external process/storage guard')
    args=parser.parse_args()
    if not args.require_guard_owner or not args.full_case or args.full:
        raise SystemExit('This writer requires a supervised, single-case owner handshake')
    if args.case_u is None or args.case_beta not in (0,10,20):
        raise SystemExit('Specify a single Figure 10 coordinate')
    if args.enable_projector_staging and not args.require_geometry_authorization:raise SystemExit('projector staging requires geometry authorization')
    if args.enable_projector_staging and not (args.enable_qt_checkpoint and args.enable_ao_checkpoint):
        raise SystemExit('projector staging requires QT and AO checkpoint modes')
    if args.full==args.full_case:raise SystemExit('Select exactly --full or --full-case; no scenario reduction')
    if args.full and (args.case_u is not None or args.case_beta is not None):raise SystemExit('Case selectors require --full-case')
    config=json.loads(Path(__file__).with_name('statistical_final_ieee_defaults_config.json').read_text())
    if args.case_u is not None:config['reported'].update(U=args.case_u,K=16-args.case_u)
    if args.case_beta is not None:config['reported']['kappa_satellite_db']=args.case_beta
    args.output=within_data_root(args.output)
    if args.output.suffix.lower()!='.json':raise SystemExit('Output must be a JSON file')
    require_new_receipt(args.output)
    owner=required_owner(args.output,args.checkpoint_dir) if args.require_guard_owner else None
    if owner is not None and not all((args.enable_ao_checkpoint, args.enable_qt_checkpoint,
                                     args.require_geometry_authorization, args.enable_projector_staging)):
        raise SystemExit('The guarded writer requires every persistence and geometry check')
    try:
        result=run(config,args.full,args.checkpoint_dir,phase_squared_tolerance=args.phase_squared_tolerance,
                   batch_started_perf=args.guard_start_perf,enable_ao_checkpoint=args.enable_ao_checkpoint,guard_owner=owner,
                   enable_qt_checkpoint=args.enable_qt_checkpoint,enable_geometry_authorization=args.require_geometry_authorization,
                   enable_projector_staging=args.enable_projector_staging)
    except StartSaved as event:
        result = {'paper_id':'hotspot-satcom', 'status':'start_saved',
                  'case_U':args.case_u, 'case_beta_db':args.case_beta, 'scheme':event.scheme,
                  'start_id':event.start_id, 'guard_start_perf':args.guard_start_perf,
                  'checkpoint_path':str(event.path), 'checkpoint_context_sha256':event.contract,
                  'checkpoint_sha256':hashlib.sha256(event.path.read_bytes()).hexdigest(),
                  'full_reproduction_pass':False}
        save_checked_receipt(args.output, result)
        print(json.dumps(result), flush=True)
        raise SystemExit(75)
    except ProjectorStageYield as event:
        result={'paper_id':'hotspot-satcom','status':'projector_stage_checkpointed','scheme':'Geometry-Projector',
                'stage_kind':event.kind,'projector_index':event.index,'checkpoint_path':event.path,
                'checkpoint_sha256':event.digest,'checkpoint_context_sha256':event.context_sha256,
                'case_U':event.case_u,'case_beta_db':event.case_beta,'guard_start_perf':args.guard_start_perf,
                'full_reproduction_pass':False,'not_a_solver_failure':True}
        save_checked_receipt(args.output,result)
        print(json.dumps(result),flush=True)
        raise SystemExit(75)
    except ProjectorStageDeadline as event:
        result={'paper_id':'hotspot-satcom','status':'projector_stage_soft_deadline','scheme':'Geometry-Projector',
                'stage_kind':event.kind,'projector_index':event.index,'case_U':event.case_u,'case_beta_db':event.case_beta,
                'guard_start_perf':args.guard_start_perf,'new_stage_accepted':False,
                'full_reproduction_pass':False,'not_a_solver_failure':True}
        save_checked_receipt(args.output,result)
        print(json.dumps(result),flush=True)
        raise SystemExit(76)
    except PhaseDeadlineBeforeInitialization as event:
        result={'paper_id':'hotspot-satcom','status':'soft_deadline_before_initialization',
                'scheme':event.scheme,'start_id':event.start_id,'case_U':event.case_u,'case_beta_db':event.case_beta,
                'guard_start_perf':args.guard_start_perf,'initialization_solver_started':False,
                'current_start_checkpoint_created':False,'full_reproduction_pass':False,'not_a_solver_failure':True}
        save_checked_receipt(args.output,result)
        print(json.dumps(result),flush=True)
        raise SystemExit(76)
    except PhaseCheckpointYield as event:
        result={'paper_id':'hotspot-satcom','status':'checkpoint_yielded','scheme':event.scheme,
                'start_id':event.start_id,'accepted_iteration':event.iteration,
                'case_U':event.case_u,'case_beta_db':event.case_beta,
                'checkpoint_path':event.checkpoint_path,'checkpoint_sha256':event.checkpoint_sha256,
                'checkpoint_context_sha256':event.context_sha256,
                'guard_start_perf':args.guard_start_perf,
                'full_reproduction_pass':False,'not_a_solver_failure':True}
        if event.phase is not None:result.update(phase=event.phase)
        if event.scheme=='AO':result.update(outer_iteration=event.outer_iteration)
        save_checked_receipt(args.output,result)
        print(json.dumps(result),flush=True)
        raise SystemExit(75)
    except PhaseStorageFailure as error:
        result={'paper_id':'hotspot-satcom','status':'checkpoint_storage_failure',
                'error':str(error),'cause':repr(error.__cause__),'full_reproduction_pass':False,
                'not_a_solver_failure':True}
        save_checked_receipt(args.output,result)
        print(json.dumps(result),flush=True)
        raise SystemExit(1)
    save_checked_receipt(args.output,result)
    print(json.dumps({'output':str(args.output),'checks':result['checks'],'source_unchanged_during_run':result['source_unchanged_during_run'],'full_reproduction_pass':False}),flush=True)
    if not all(result['checks'].values()) or not result['source_unchanged_during_run'] or not result['runtime_unchanged_during_run']:raise SystemExit(1)
