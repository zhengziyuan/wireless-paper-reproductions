"""Stubbed entry plumbing only; no optimizer, numerical result, or storage guard."""
import ast
import contextlib
import copy
import importlib.util
import io
import sys
import tempfile
import types
import unittest
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch


def load_entry():
    numpy = types.ModuleType('numpy')
    numpy.random = types.SimpleNamespace(default_rng=lambda seed: ('fake-rng', seed))
    geometry = types.ModuleType('scenario_geometry')
    geometry.sample_scenario = lambda scene, rng: {'fixture': True, 'noise': 1.0}
    ensemble = types.ModuleType('statistical_ensemble')
    ensemble.GATES = ('physical_constraint_pass', 'convergence_pass', 'solver_primal_pass', 'qt_sdr_bound_pass')
    def designs(scene, f, load_start, save_start, emit, *, load_mc=None, save_mc=None,phase_store_factory=None,phase_due=None,ao_store_factory=None,save_failure=None,qt_store_factory=None,geometry_gate=None):
        record = {'start_id': 0, 'scheme': 'AO', 'executed': True,
                  'checks': {k: True for k in ensemble.GATES},
                  'final_state': {'no_ris': False, 'phi': {'real': [2.0] + [1.0]*24, 'imag': [0.0]*25},
                                  'W': {'real': [[0.0]*16 for _ in range(16)], 'imag': [[0.0]*16 for _ in range(16)]}},
                  'evaluation': {'total_power': 0.0, 'sinr': [0.0]*16, 'hu_sum_rate': 0.0}}
        save_start('AO', 0, record)
        return {'checks': record['checks'], 'stub_record': record, 'stub_scene': scene}
    ensemble.designs = designs
    support = types.ModuleType('run_support')
    support.source_hashes = lambda paths: {'synthetic': 'stub'}
    support.unchanged = lambda hashes: True
    support.numerical_json = lambda value: value
    support.checkpoint_contract = lambda scene, hashes: {'scene': copy.deepcopy(scene)}
    support.load_checkpoint = lambda path, contract: None
    modules = {'numpy': numpy, 'scenario_geometry': geometry, 'statistical_ensemble': ensemble, 'run_support': support}
    path = Path(__file__).with_name('run_statistical_final_ieee_defaults.py')
    spec = importlib.util.spec_from_file_location('case13_stub_entry', path)
    module = importlib.util.module_from_spec(spec)
    with patch.dict(sys.modules, modules): spec.loader.exec_module(module)
    module.runtime_binding=lambda:{'synthetic_runtime':True}
    return module


def config():
    return {'scenario_variant': 'final-IEEE-fig10-global-defaults-3dB-0dB-v1',
            'reported': {'U': 1, 'K': 15, 'kappa_satellite_db': 20,
                         'kappa_ground_db': 0, 'nhu_statistical_sinr_db': 3,
                         'nhu_sinr_db': 3, 'N': 16, 'J': 16, 'M': 25},
            'tuned_not_reported': {'monte_carlo_realizations': 1000, 'seed': 2,'rgd_max_iterations':100000,
                                   'ao_max_iterations':200,'qt_max_iterations':200,'relative_tolerance':1e-4,'gradient_tolerance':1e-6},
            'geometry_contract': 'fixture'}


class EntryPhaseTests(unittest.TestCase):
    def test_cli_requires_checkpoint_directory(self):
        source = Path(__file__).with_name('run_statistical_final_ieee_defaults.py').read_text(encoding='utf-8')
        tree = ast.parse(source)
        arguments = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
                     and isinstance(node.func, ast.Attribute) and node.func.attr == 'add_argument'
                     and any(isinstance(a, ast.Constant) and a.value == '--checkpoint-dir' for a in node.args)]
        self.assertEqual(len(arguments), 1)
        self.assertTrue(any(k.arg == 'required' and isinstance(k.value, ast.Constant) and k.value.value is True
                            for k in arguments[0].keywords))

    def test_phase_validation_reaches_start_before_case_gate(self):
        entry = load_entry(); original = config()
        with contextlib.redirect_stdout(io.StringIO()):
            result = entry.run(original, False, phase_squared_tolerance=1e-12)
        case = result['cases'][0]; record = case['stub_record']
        self.assertFalse(record['checks']['physical_constraint_pass'])
        self.assertTrue(record['original_checks_before_phase']['physical_constraint_pass'])
        self.assertFalse(result['checks']['physical_constraint_pass'])
        self.assertEqual(case['stub_scene']['verification_controls']['phase_squared_magnitude_tolerance'], 1e-12)
        self.assertNotIn('verification_controls', original)
        self.assertFalse(result['full_reproduction_pass'])
        self.assertTrue(result['phase_gate_affects_start_selection_and_subsequent_monte_carlo'])
        self.assertTrue(result['phase_filtered_selection_is_not_authenticated_as_original_author_policy'])

    def test_missing_invalid_tolerance_cannot_start(self):
        entry = load_entry()
        entry.sample_scenario = lambda *args: self.fail('science must not start')
        with self.assertRaises(TypeError): entry.run(config(), False)
        for value in (None, -1.0, float('nan')):
            with self.assertRaises(ValueError): entry.run(config(), False, phase_squared_tolerance=value)

    def test_checkpoint_contract_rejects_changed_tolerance_before_scenario(self):
        entry = load_entry(); receipts = {}; samples = []
        entry.within_data_root = lambda path: path
        entry.require_no_partial = entry.require_new_receipt = lambda path: path
        def load(path, contract):
            saved = receipts.get(str(path))
            if saved is not None and saved['contract'] != contract:
                raise RuntimeError('checkpoint contract mismatch')
            return copy.deepcopy(saved)
        def save(path, value, **kwargs):
            if str(path) in receipts: raise AssertionError('unexpected overwrite')
            receipts[str(path)] = copy.deepcopy(value)
        entry.load_checkpoint = load; entry.save_receipt_exclusive = save
        entry.sample_scenario = lambda scene, rng: samples.append(scene) or {'fixture': True, 'noise': 1.0}
        with contextlib.redirect_stdout(io.StringIO()):
            first = entry.run(config(), False, Path('synthetic'), phase_squared_tolerance=1e-12)
            again = entry.run(config(), False, Path('synthetic'), phase_squared_tolerance=1e-12)
            with self.assertRaisesRegex(RuntimeError, 'contract mismatch'):
                entry.run(config(), False, Path('synthetic'), phase_squared_tolerance=1e-10)
        self.assertEqual(len(samples), 1)
        self.assertEqual(first['cases'], again['cases'])
        self.assertEqual(len(receipts), 2)

    def test_checkpoint_contract_rejects_runtime_or_thread_change_before_scenario(self):
        entry=load_entry();receipts={};samples=[]
        runtime={'packages':{'numpy':'2.3.5','scipy':'1.18.1','cvxpy':'1.9.3',
                             'clarabel':'0.11.1','scs':'3.3.1'},'threads':{'OPENBLAS_NUM_THREADS':'1'}}
        entry.runtime_binding=lambda:copy.deepcopy(runtime)
        entry.within_data_root=lambda path:path
        entry.require_no_partial=entry.require_new_receipt=lambda path:path
        def load(path,contract):
            saved=receipts.get(str(path))
            if saved is not None and saved['contract']!=contract:raise RuntimeError('checkpoint contract mismatch')
            return copy.deepcopy(saved)
        def save(path,value,**kwargs):
            if str(path) in receipts:raise AssertionError('unexpected overwrite')
            receipts[str(path)]=copy.deepcopy(value)
        entry.load_checkpoint=load;entry.save_receipt_exclusive=save
        entry.sample_scenario=lambda scene,rng:samples.append(scene) or {'fixture':True,'noise':1.0}
        with contextlib.redirect_stdout(io.StringIO()):
            entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)
            for field in ('numpy','scipy','cvxpy','clarabel','scs'):
                prior=runtime['packages'][field];runtime['packages'][field]='different'
                with self.subTest(package=field),self.assertRaisesRegex(RuntimeError,'contract mismatch'):
                    entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)
                runtime['packages'][field]=prior
            runtime['threads']['OPENBLAS_NUM_THREADS']='2'
            with self.assertRaisesRegex(RuntimeError,'contract mismatch'):
                entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)
        self.assertEqual(len(samples),1,'changed runtime must fail before scenario generation')
        self.assertEqual(len(receipts),2,'old receipts must be preserved')

    def test_runtime_change_rejects_start_only_or_mc_only_before_scenario(self):
        for retained_kind in ('start','mc'):
            with self.subTest(retained=retained_kind):
                entry=load_entry();receipts={};samples=[]
                runtime={'packages':{'numpy':'2.3.5'},'threads':{'OPENBLAS_NUM_THREADS':'1'}}
                entry.runtime_binding=lambda:copy.deepcopy(runtime)
                entry.within_data_root=lambda path:path
                entry.require_no_partial=entry.require_new_receipt=lambda path:path
                def load(path,contract):
                    saved=receipts.get(str(path))
                    if saved is not None and saved['contract']!=contract:raise RuntimeError('checkpoint contract mismatch')
                    return copy.deepcopy(saved)
                def save(path,value,**kwargs):
                    if str(path) in receipts:raise AssertionError('unexpected overwrite')
                    receipts[str(path)]=copy.deepcopy(value)
                entry.load_checkpoint=load;entry.save_receipt_exclusive=save
                entry.sample_scenario=lambda scene,rng:samples.append(scene) or {'fixture':True,'noise':1.0}
                with contextlib.redirect_stdout(io.StringIO()):
                    entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)
                complete=next(key for key in receipts if key.endswith('complete-case.json'))
                start=next(key for key in receipts if key.endswith('AO-start0.json'))
                contract=copy.deepcopy(receipts[start]['contract']);del receipts[complete]
                if retained_kind=='mc':
                    mc=start.replace('AO-start0.json','mc-after100.json')
                    receipts[mc]={'contract':contract,'actual_mc':{'next_draw':100}}
                    del receipts[start]
                before=copy.deepcopy(receipts)
                runtime['threads']['OPENBLAS_NUM_THREADS']='2'
                with self.assertRaisesRegex(RuntimeError,'contract mismatch'):
                    with contextlib.redirect_stdout(io.StringIO()):
                        entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)
                self.assertEqual(len(samples),1,'mismatch must fail before new scenario generation')
                self.assertEqual(receipts,before,'existing receipt must not be overwritten')

    def test_phase_preflight_failure_stops_before_scenario_or_design(self):
        entry=load_entry()
        entry.within_data_root=lambda path:path
        entry.require_no_partial=lambda path:path
        entry.load_checkpoint=lambda *args:None
        entry.preflight_existing_phase=lambda *args:(_ for _ in ()).throw(ValueError('corrupt chain'))
        entry.sample_scenario=lambda *args:self.fail('scenario must not start after failed phase preflight')
        entry.designs=lambda *args,**kwargs:self.fail('design must not start after failed phase preflight')
        with self.assertRaisesRegex(entry.PhaseStorageFailure,'chain preflight'):
            entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)

    def test_ao_preflight_failure_stops_before_scenario_or_design(self):
        entry=load_entry()
        entry.within_data_root=lambda path:path
        entry.require_no_partial=lambda path:path
        entry.load_checkpoint=lambda *args:None
        entry.preflight_existing_phase=lambda *args:None
        entry.preflight_existing_ao=lambda *args,**kwargs:(_ for _ in ()).throw(ValueError('corrupt AO chain'))
        entry.sample_scenario=lambda *args:self.fail('scenario must not start after failed AO preflight')
        entry.designs=lambda *args,**kwargs:self.fail('design must not start after failed AO preflight')
        with self.assertRaisesRegex(entry.PhaseStorageFailure,'chain preflight'):
            entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12,enable_ao_checkpoint=True)

    def test_guard_owner_contract_mismatch_stops_before_scenario_or_design(self):
        entry=load_entry()
        entry.within_data_root=lambda path:path
        entry.checkpoint_contract=lambda *args:{'sha256':'1'*64}
        entry.sample_scenario=lambda *args:self.fail('scenario must not start after guard contract mismatch')
        entry.designs=lambda *args,**kwargs:self.fail('design must not start after guard contract mismatch')
        with self.assertRaisesRegex(entry.PhaseStorageFailure,'owner contract mismatch'):
            entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12,
                      guard_owner={'contract_sha256':'0'*64})

    def test_solver_failure_evidence_blocks_next_entry_before_scenario(self):
        base=fixture_root()/'synthetic-tests'
        with tempfile.TemporaryDirectory(prefix='entry-failure-',dir=base) as name:
            root=Path(name);self.assertEqual(root.resolve().parent,base.resolve())
            entry=load_entry();entry.within_data_root=lambda value:value
            def failed_designs(*args,save_failure=None,**kwargs):
                error=RuntimeError('synthetic solver failure')
                save_failure('AO',0,error,{'fixture':{'noise':float('inf')}})
                raise entry.PhaseStorageFailure('solver failure evidence retained')
            entry.designs=failed_designs
            with self.assertRaisesRegex(entry.PhaseStorageFailure,'solver failure evidence retained'):
                entry.run(config(),False,root,phase_squared_tolerance=1e-12)
            failure=root/'final-IEEE-fig10-3dB-0dB-v1'/'U1-beta20'/'AO-start0-failure.json'
            self.assertTrue(failure.exists())
            entry.sample_scenario=lambda *args:self.fail('must reject retained solver failure before scenario')
            with self.assertRaisesRegex(entry.PhaseStorageFailure,'retained solver failure evidence'):
                entry.run(config(),False,root,phase_squared_tolerance=1e-12)

    def test_unknown_phase_remains_unknown_at_start(self):
        entry = load_entry()
        def designs(scene, f, load_start, save_start, emit, *, load_mc=None, save_mc=None,phase_store_factory=None,phase_due=None,ao_store_factory=None,save_failure=None,qt_store_factory=None,geometry_gate=None):
            record = {'start_id': 0, 'scheme': 'AO', 'executed': True,
                      'checks': {k: True for k in entry.GATES},
                      'final_state': {'no_ris': False,
                                      'W': {'real': [[0.0]*16 for _ in range(16)], 'imag': [[0.0]*16 for _ in range(16)]}},
                      'evaluation': {'total_power': 0.0, 'sinr': [0.0]*16, 'hu_sum_rate': 0.0}}
            save_start('AO', 0, record)
            return {'checks': record['checks'], 'stub_record': record}
        entry.designs = designs
        with contextlib.redirect_stdout(io.StringIO()):
            result = entry.run(config(), False, phase_squared_tolerance=1e-12)
        record = result['cases'][0]['stub_record']
        self.assertIsNone(record['checks']['physical_constraint_pass'])
        self.assertIsNone(record['conditional_phase_assessment']['gate'])
        self.assertFalse(result['checks']['physical_constraint_pass'])

    def test_bad_noise_stops_before_design(self):
        entry = load_entry()
        entry.sample_scenario = lambda *args: {'noise': float('inf')}
        entry.designs = lambda *args: self.fail('design must not run')
        with self.assertRaisesRegex(ValueError, 'external guard must retain this failure'):
            entry.run(config(), False, phase_squared_tolerance=1e-12)

    def test_bad_noise_unique_failure_receipt_and_no_design(self):
        entry = load_entry(); saved = {}
        entry.within_data_root = lambda path: path
        entry.require_no_partial = lambda path: path
        entry.require_new_receipt = lambda path: path if str(path) not in saved else (_ for _ in ()).throw(FileExistsError('existing receipt'))
        entry.load_checkpoint = lambda *args: None
        entry.save_receipt_exclusive = lambda path, value: saved.__setitem__(str(path), copy.deepcopy(value))
        entry.sample_scenario = lambda *args: {'noise': float('inf')}
        entry.designs = lambda *args: self.fail('design must not run')
        with self.assertRaisesRegex(ValueError, 'failure receipt='):
            entry.run(config(), False, Path('synthetic'), phase_squared_tolerance=1e-12)
        self.assertEqual(len(saved), 1)
        path, receipt = next(iter(saved.items()))
        self.assertTrue(path.endswith('scenario-noise-failure.json'))
        self.assertEqual(receipt['stage'], 'scenario_noise_preflight')
        self.assertFalse(receipt['optimizer_started'])
        self.assertFalse(receipt['eligible_as_valid_checkpoint'])
        self.assertEqual(receipt['contract']['scene']['verification_controls']['phase_squared_magnitude_tolerance'], 1e-12)
        self.assertEqual(receipt['observed_noise']['nonfinite_binary64_be_hex'], '7ff0000000000000')
        previous = copy.deepcopy(saved)
        with self.assertRaises(FileExistsError):
            entry.run(config(), False, Path('synthetic'), phase_squared_tolerance=1e-12)
        self.assertEqual(saved, previous)

    def test_nonfinite_failure_is_written_as_evidence_not_a_valid_checkpoint(self):
        entry = load_entry(); saved = []
        entry.save_receipt_exclusive = lambda path, value: saved.append(copy.deepcopy(value))
        entry.save_checked_receipt(Path('synthetic'), {'actual_start': {'sinr': [float('inf')]}})
        self.assertEqual(saved[0]['nonfinite_value_encoding']['tagged_values'], 1)
        self.assertEqual(saved[0]['actual_start']['sinr'][0]['nonfinite_binary64_be_hex'], '7ff0000000000000')
        with self.assertRaisesRegex(RuntimeError, 'cannot be resumed'):
            entry.reject_failed_nonfinite_checkpoint(saved[0])

    def test_mc_checkpoint_resume_and_missing_predecessor_fail_closed(self):
        entry=load_entry(); saved={}; seen=[]
        entry.within_data_root=lambda path:path
        entry.require_no_partial=lambda path:path
        entry.require_new_receipt=lambda path:path if str(path) not in saved else (_ for _ in ()).throw(FileExistsError('existing'))
        def load(path,contract):
            record=saved.get(str(path))
            if record is not None and record['contract']!=contract:raise RuntimeError('contract mismatch')
            return copy.deepcopy(record)
        entry.load_checkpoint=load
        entry.save_receipt_exclusive=lambda path,value: saved.__setitem__(str(path),copy.deepcopy(value))
        class Interrupt(Exception):pass
        def designs(scene,f,load_start,save_start,emit,*,load_mc,save_mc,phase_store_factory=None,phase_due=None,ao_store_factory=None,save_failure=None,qt_store_factory=None,geometry_gate=None):
            prior=load_mc();seen.append(prior)
            if prior is None:
                save_mc(100,{'next_draw':100,'synthetic_fixture':True})
                raise Interrupt
            self.assertEqual(prior['next_draw'],100)
            save_mc(200,{'next_draw':200,'synthetic_fixture':True})
            return {'checks':{key:True for key in entry.GATES}}
        entry.designs=designs
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(Interrupt):entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)
            result=entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)
        self.assertEqual(seen[0],None);self.assertEqual(seen[1]['next_draw'],100)
        self.assertTrue(result['checks']['physical_constraint_pass'])
        complete=next(key for key in saved if key.endswith('complete-case.json'))
        first=next(key for key in saved if key.endswith('mc-after100.json'))
        del saved[complete];del saved[first]
        with self.assertRaisesRegex(RuntimeError,'missing predecessor'):
            with contextlib.redirect_stdout(io.StringIO()):
                entry.run(config(),False,Path('synthetic'),phase_squared_tolerance=1e-12)


if __name__ == '__main__': unittest.main()
