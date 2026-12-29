"""Local synthetic checkpoint integration; no paper scenario or CVX solve."""
import copy
import contextlib
import io
import json
import shutil
import time
import unittest
import uuid
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch

import numpy as np
import statistical
import rgd_spectral_controls as rgd
import statistical_ensemble as ensemble
import paired_mc_resume
import run_statistical_final_ieee_defaults as final_entry
from twostage_phase_checkpoint import (TwoStagePhaseStore,geometry_digest,
                                        PhaseCheckpointYield,PhaseStorageFailure,preflight_existing_phase)
from qt_checkpoint import QTCheckpointStore,preflight_existing_qt,parent_phase_identity


class TwoStageCheckpointTests(unittest.TestCase):
    def setUp(self):
        self.base=fixture_root()/'case13-twostage-checkpoint-synthetic-v1'
        self.base.mkdir(exist_ok=True)
        self.assertEqual(self.base.resolve().parent,fixture_root().resolve())
        self.root=self.base/uuid.uuid4().hex
        self.root.mkdir()
        self.assertEqual(self.root.resolve().parent,self.base.resolve())
        self.keep=True
        self.phi=np.exp(1j*np.array([2.6,-2.4,1.2]))
        self.W=np.eye(16,dtype=np.complex128);self.P=np.array([1.0])
        self.inputs={'direct_mean':np.ones((1,16)), 'nhu_mean':np.ones((15,16))}
        self.fixture={'mean_inputs':self.inputs,'noise':1.0,'power':100.0,'phi0':self.phi.copy()}
        self.config={'reported':{'nhu_statistical_sinr_db':3},'tuned_not_reported':{
            'initialization_solver':'synthetic','solver_options':{},'rgd_max_iterations':100,
            'gradient_tolerance':1e-5}}
        self.weights=np.array([1.,2.,0.7]);self.init_calls=[]
        def criterion(x,z,P):
            return float(np.real(np.vdot(self.weights,z))),1j*z*np.imag(np.conj(z)*self.weights)
        def increment(x,old,new,P):return float(np.real(np.vdot(self.weights,new-old)))
        status={'converged':True,'numerical':{'solver_primal_pass':True,'qt_sdr_bound_pass':True}}
        self.patches=[patch.object(ensemble,'moments',lambda *args:(np.zeros((1,16,16)),np.zeros((15,16,16)),np.zeros((1,16)),None)),
            patch.object(ensemble,'feasible_initialization',lambda *args:self.init_calls.append(True) or self.W.copy()),
            patch.object(ensemble,'feasible_start',lambda Q,Psi,W,*args:(W,{'physical_feasibility_pass':True})),
            patch.object(ensemble,'criterion_value_gradient',criterion),patch.object(rgd,'criterion_increment',increment),
            patch.object(ensemble,'qt_loop',lambda Q,Psi,W,*args:(W,[1.,2.],{'converged':True},[])),
            patch.object(ensemble,'scheme_status',lambda *args:copy.deepcopy(status)),
            patch.object(ensemble,'evaluate',lambda *args:{'total_power':16.,'sinr':np.ones(16)*3.,'hu_sum_rate':1.})]
        for item in self.patches:item.start();self.addCleanup(item.stop)

    def tearDown(self):
        # The sole recursive removal is this test's fresh synthetic UUID tree.
        # Leave it intact on failure; never touch a pre-existing checkpoint.
        if not self.keep:
            self.assertEqual(self.root.resolve().parent,self.base.resolve())
            shutil.rmtree(self.root)

    def _factory(self,budget):
        def factory(start_id,phi,P):
            return TwoStagePhaseStore(self.root/'phase',{'synthetic_contract':True},
                geometry_digest(self.inputs,P,phi,1.0,100.0,start_id),{'synthetic_runtime':True},
                start_id,phi.shape,self.W.shape,100,batch_budget=budget)
        return factory

    def test_interrupted_phase_persists_and_resumes_same_trajectory(self):
        baseline=ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P)
        self.init_calls.clear();budget={'written':0}
        with self.assertRaises(PhaseCheckpointYield) as event:
            ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                   phase_store_factory=self._factory(budget),phase_due=lambda:bool(self.init_calls))
        self.assertEqual(event.exception.iteration,1)
        self.assertTrue((self.root/'phase'/'initial.json').is_file())
        self.assertTrue((self.root/'phase'/'phase-000001.json').is_file())
        self.assertFalse((self.root/'phase'/'writer.lock').exists())
        resumed=ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                       phase_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        self.assertEqual(len(self.init_calls),1,'resume must reuse the original initialized beam')
        self.assertEqual(resumed['history'],baseline['history'])
        self.assertEqual(resumed['status'],baseline['status'])
        self.assertEqual(resumed['initial_state'],baseline['initial_state'])
        self.assertEqual(resumed['final_state'],baseline['final_state'])
        self.assertTrue((self.root/'phase'/'phase-000002.json').is_file())
        self.keep=False

    def test_twostage_qt_resumes_each_solver_iteration_with_bound_parent(self):
        self.config['tuned_not_reported'].update(solver='synthetic',qt_max_iterations=5,relative_tolerance=1e-4)
        calls={'qt':0,'phase':0};original=ensemble.criterion_value_gradient
        def criterion(*args):calls['phase']+=1;return original(*args)
        def evaluate(Q,Psi,W,noise):
            return {'total_power':16.,'sinr':np.ones(16)*3.,'hu_sum_rate':float(W[0,0].real)}
        def update(Q,Psi,W,*args):
            calls['qt']+=1;previous=float(W[0,0].real)
            delta=1. if previous<1.5 else (0.5 if previous<2.4 else 1e-6)
            new=W.copy();new[0,0]+=delta
            return new,{'after':{'hu_sum_rate':float(new[0,0].real)},
                        'solver_diagnostics':{'constraint_max_relative_violation':0.},'qt_bound_max_violation':0.}
        trigger=[False]
        def qt_factory(start_id,phi,P,*,scheme,parent_phase):
            class Controlled(QTCheckpointStore):
                def _append(inner,kind,payload):
                    result=super()._append(kind,payload);trigger[0]=True;return result
            return Controlled(self.root/'qt',{'synthetic_contract':True},
                geometry_digest(self.inputs,P,phi,1.,100.,start_id),{'synthetic_runtime':True},
                start_id,phi.shape,self.W.shape,5,1e-4,scheme=scheme,parent_phase=parent_phase)
        with patch.object(ensemble,'criterion_value_gradient',criterion),patch.object(ensemble,'evaluate',evaluate), \
             patch.object(ensemble,'qt_loop',statistical.qt_loop),patch.object(statistical,'evaluate',evaluate), \
             patch.object(statistical,'active_qt_update',update),patch.object(ensemble,'active_qt_update',update):
            baseline=ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P)
            baseline_qt=calls['qt'];calls.update(qt=0,phase=0);self.init_calls.clear();phase_calls=None
            for kind in ('initial','qt_accepted','qt_accepted','qt_accepted'):
                trigger[0]=False
                with self.assertRaises(PhaseCheckpointYield) as caught:
                    ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                        phase_store_factory=self._factory({'written':0}),qt_store_factory=qt_factory,
                        phase_due=lambda:trigger[0])
                self.assertEqual((caught.exception.scheme,caught.exception.phase),('TwoStage',kind))
                if phase_calls is None:phase_calls=calls['phase']
                self.assertEqual(calls['phase'],phase_calls)
            result=ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                      phase_store_factory=self._factory({'written':0}),qt_store_factory=qt_factory,phase_due=lambda:False)
        for key in ('history','status','initial_state','final_state','checks'):self.assertEqual(result[key],baseline[key])
        self.assertEqual(calls['qt'],baseline_qt);self.assertEqual(len(self.init_calls),1)
        context=json.loads((self.root/'qt'/'event-00000001.json').read_text(encoding='utf-8'))['payload']['context']
        self.assertEqual(context['scheme'],'TwoStage');self.assertIsInstance(context['parent_phase'],dict)
        self.assertEqual(context['parent_phase'],parent_phase_identity(self.root/'phase'/'finished.json'))
        wrong_parent=dict(context['parent_phase'],finished_sha256='0'*64)
        with self.assertRaisesRegex(ValueError,'context mismatch'):
            preflight_existing_qt(self.root/'qt',{'synthetic_contract':True},{'synthetic_runtime':True},
                0,self.phi.shape,self.W.shape,5,1e-4,enabled=True,scheme='TwoStage',parent_phase=wrong_parent)
        self.keep=False

    def test_final_entry_twostage_qt_and_tampered_parent(self):
        self.phi=np.exp(1j*np.resize(np.array([2.6,-2.4,1.2]),25))
        self.weights=np.resize(np.array([1.,2.,0.7]),25);clock=[0.];target=['initial'];markers=[];qt_calls=[]
        scene={'scenario_variant':'final-IEEE-fig10-global-defaults-3dB-0dB-v1',
            'reported':{'U':1,'K':15,'kappa_satellite_db':20,'kappa_ground_db':0,
                        'nhu_statistical_sinr_db':3,'nhu_sinr_db':3,'N':16,'J':16,'M':25},
            'tuned_not_reported':dict(self.config['tuned_not_reported'],seed=7,monte_carlo_realizations=1000,
                        ao_max_iterations=200,qt_max_iterations=5,relative_tolerance=1e-4,solver='synthetic'),
            'geometry_contract':'synthetic','initialization_ensemble':{'synthetic':True}}
        def sample(scene,rng):
            marker=float(rng.random());markers.append(marker)
            return {'mean_inputs':dict(self.inputs,synthetic_rng_marker=np.array([marker])),
                    'noise':1.,'power':100.,'phi0':self.phi.copy()}
        def evaluate(Q,Psi,W,noise):
            return {'total_power':16.,'sinr':np.ones(16)*3.,'hu_sum_rate':float(W[0,0].real)}
        def update(Q,Psi,W,*args):
            qt_calls.append(True);previous=float(W[0,0].real)
            delta=1. if previous<1.5 else (0.5 if previous<2.4 else 1e-6)
            new=W.copy();new[0,0]+=delta
            return new,{'after':{'hu_sum_rate':float(new[0,0].real)},
                'solver_diagnostics':{'constraint_max_relative_violation':0.},'qt_bound_max_violation':0.}
        def mc(config,U,noise,states,*args,**kwargs):
            return ({name:[1.]*1000 for name in states},{name:np.zeros((16,16)) for name in states})
        class Controlled(QTCheckpointStore):
            def _append(inner,kind,payload):
                result=super()._append(kind,payload)
                if kind==target[0]:clock[0]=451.
                return result
        patches=[patch.object(final_entry,'within_data_root',lambda p:p),
            patch.object(final_entry,'source_hashes',lambda paths:{'synthetic':'source'}),
            patch.object(final_entry,'unchanged',lambda hashes:True),patch.object(final_entry,'sample_scenario',sample),
            patch.object(final_entry,'QTCheckpointStore',Controlled),patch.object(final_entry.time,'perf_counter',lambda:clock[0]),
            patch.object(ensemble,'NAMES',('TwoStage',)),patch.object(ensemble,'start_phases',lambda phi,seed,U:[phi.copy(),phi.copy()]),
            patch.object(ensemble,'expected_projector_square',return_value=self.P),patch.object(ensemble,'evaluate',evaluate),
            patch.object(ensemble,'active_qt_update',update),patch.object(paired_mc_resume,'paired_draws',mc)]
        with contextlib.ExitStack() as stack:
            for item in patches:stack.enter_context(item)
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            for index,kind in enumerate(('initial','qt_accepted','qt_accepted','qt_accepted')):
                clock[0]=0.;target[0]=kind
                with self.assertRaises(PhaseCheckpointYield) as caught:
                    final_entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                                    batch_started_perf=0.,enable_qt_checkpoint=True)
                self.assertEqual((caught.exception.scheme,caught.exception.phase),('TwoStage',kind))
                if index==0:
                    phase=self.root/'resumed'/'final-IEEE-fig10-3dB-0dB-v1'/'U1-beta20'/'TwoStage-start0-phase'/'finished.json'
                    original=phase.read_bytes();altered=json.loads(original)
                    altered['last_segment_sha256']='0'*64;phase.write_text(json.dumps(altered),encoding='utf-8')
                    before=(len(markers),len(qt_calls));clock[0]=0.
                    with self.assertRaises(PhaseStorageFailure):
                        final_entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                                        batch_started_perf=0.,enable_qt_checkpoint=True)
                    self.assertEqual((len(markers),len(qt_calls)),before)
                    phase.write_bytes(original)
            clock[0]=0.;target[0]=None
            resumed=final_entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                                    batch_started_perf=0.,enable_qt_checkpoint=True)
            clock[0]=0.
            baseline=final_entry.run(scene,False,self.root/'baseline',phase_squared_tolerance=1e-12,
                                     batch_started_perf=0.,enable_qt_checkpoint=True)
        self.assertTrue(all(marker==markers[0] for marker in markers))
        a=resumed['cases'][0]['schemes']['TwoStage']['all_start_records']
        b=baseline['cases'][0]['schemes']['TwoStage']['all_start_records']
        for left,right in zip(a,b):
            for key in ('history','status','initial_state','final_state','checks'):self.assertEqual(left[key],right[key])
        self.keep=False

    def test_existing_lock_stops_before_solver_and_is_retained(self):
        folder=self.root/'phase';folder.mkdir();lock=folder/'writer.lock'
        with lock.open('x',encoding='utf-8') as stream:stream.write('prior failure')
        with self.assertRaises(PhaseStorageFailure):
            ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                   phase_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        self.assertEqual(lock.read_text(encoding='utf-8'),'prior failure')
        self.assertEqual(self.init_calls,[])
        self.keep=False

    def test_qt_interruption_reuses_finished_phase_without_new_evaluations(self):
        class SimulatedHardStop(BaseException):pass
        original=ensemble.criterion_value_gradient;calls=[]
        def criterion(*args):calls.append(True);return original(*args)
        with patch.object(ensemble,'criterion_value_gradient',criterion), \
             patch.object(ensemble,'qt_loop',side_effect=SimulatedHardStop):
            with self.assertRaises(SimulatedHardStop):
                ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                    phase_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        finished=self.root/'phase'/'finished.json'
        self.assertTrue(finished.is_file())
        self.assertFalse((self.root/'phase'/'writer.lock').exists())
        before=len(calls);self.assertGreater(before,0)
        with patch.object(ensemble,'criterion_value_gradient',criterion):
            record=ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                phase_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        self.assertEqual(len(calls),before,'completed phase must not evaluate another gradient')
        self.assertTrue(record['status']['converged'])
        self.assertEqual(len(self.init_calls),1,'QT recovery must reuse the original initialized beam')
        self.keep=False

    def test_modified_initialization_breaks_chain_and_preserves_lock(self):
        with self.assertRaises(PhaseCheckpointYield):
            ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                   phase_store_factory=self._factory({'written':0}),phase_due=lambda:bool(self.init_calls))
        initial=self.root/'phase'/'initial.json';record=json.loads(initial.read_text(encoding='utf-8'))
        raw=record['W0']['bytes_hex'];record['W0']['bytes_hex']=raw[:-1]+('1' if raw[-1]!='1' else '2')
        initial.write_text(json.dumps(record),encoding='utf-8')  # deliberately corrupt this test's own data
        with self.assertRaises(PhaseStorageFailure):
            ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                   phase_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        self.assertTrue((self.root/'phase'/'writer.lock').is_file())
        self.assertTrue((self.root/'phase'/'phase-000001.json').is_file())
        self.assertEqual(len(self.init_calls),1)
        self.keep=False

    def test_read_only_preflight_rejects_corrupt_chain_before_any_writer(self):
        with self.assertRaises(PhaseCheckpointYield):
            ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                   phase_store_factory=self._factory({'written':0}),phase_due=lambda:bool(self.init_calls))
        folder=self.root/'phase';initial=folder/'initial.json';record=json.loads(initial.read_text(encoding='utf-8'))
        raw=record['W0']['bytes_hex'];record['W0']['bytes_hex']=raw[:-1]+('1' if raw[-1]!='1' else '2')
        initial.write_text(json.dumps(record),encoding='utf-8')
        with self.assertRaisesRegex(ValueError,'context or sequence mismatch'):
            preflight_existing_phase(folder,{'synthetic_contract':True},{'synthetic_runtime':True},
                                     0,self.phi.shape,self.W.shape,100)
        self.assertFalse((folder/'writer.lock').exists(),'read-only preflight must not create a lock')
        self.assertTrue((folder/'phase-000001.json').is_file())
        self.keep=False

    def test_source_change_refuses_recovery_before_initialization(self):
        def factory(start_id,phi,P):
            return TwoStagePhaseStore(self.root/'phase',{'synthetic_contract':True},
                geometry_digest(self.inputs,P,phi,1.0,100.0,start_id),{'synthetic_runtime':True},
                start_id,phi.shape,self.W.shape,100,source_check=lambda:False)
        with self.assertRaises(PhaseStorageFailure):
            ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                   phase_store_factory=factory,phase_due=lambda:False)
        self.assertEqual(self.init_calls,[])
        self.assertTrue((self.root/'phase'/'writer.lock').is_file())
        self.keep=False

    def test_periodic_snapshots_store_only_history_delta(self):
        ticks=[0.0]
        def fake_clock():ticks[0]+=61.0;return ticks[0]
        with patch.object(ensemble.time,'perf_counter',fake_clock):
            result=ensemble.execute_start('TwoStage',self.config,self.fixture,self.phi,0,self.P,
                                          phase_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        folder=self.root/'phase';segments=sorted(folder.glob('phase-*.json'))
        self.assertGreater(len(segments),2)
        rows=[json.loads(p.read_text(encoding='utf-8')) for p in segments]
        self.assertEqual(rows[0]['history_before'],0)
        self.assertTrue(all(len(row['history_delta'])==1 for row in rows[1:]))
        self.assertEqual(sum(len(row['history_delta']) for row in rows),len(result['history']['phase']))
        self.assertTrue((folder/'finished.json').is_file())
        self.keep=False

    def test_yield_is_not_a_failed_start_and_cannot_reach_mc(self):
        save_start=unittest.mock.Mock();load_mc=unittest.mock.Mock();save_mc=unittest.mock.Mock()
        config={'tuned_not_reported':{'seed':3,'monte_carlo_realizations':1000}}
        event=PhaseCheckpointYield('TwoStage',0,4,'synthetic-path','digest','context')
        with patch.object(ensemble,'NAMES',('TwoStage',)), \
             patch.object(ensemble,'start_phases',return_value=[self.phi]), \
             patch.object(ensemble,'expected_projector_square',return_value=self.P), \
             patch.object(ensemble,'execute_start',side_effect=event):
            with self.assertRaises(PhaseCheckpointYield):
                ensemble.designs(config,self.fixture,save_start=save_start,load_mc=load_mc,save_mc=save_mc)
        save_start.assert_not_called();load_mc.assert_not_called();save_mc.assert_not_called()
        self.keep=False

    def test_final_entry_multiple_yields_reuse_parent_and_fixed_rng(self):
        self.phi=np.exp(1j*np.resize(np.array([2.6,-2.4,1.2]),25))
        self.weights=np.resize(np.array([1.0,2.0,0.7]),25)
        scene={'scenario_variant':'final-IEEE-fig10-global-defaults-3dB-0dB-v1',
               'reported':{'U':1,'K':15,'kappa_satellite_db':20,'kappa_ground_db':0,
                           'nhu_statistical_sinr_db':3,'nhu_sinr_db':3,'N':16,'J':16,'M':25},
               'tuned_not_reported':dict(self.config['tuned_not_reported'],seed=7,monte_carlo_realizations=1000,
                                         ao_max_iterations=200,qt_max_iterations=200,relative_tolerance=1e-4),
               'geometry_contract':'synthetic','initialization_ensemble':{'synthetic':True}}
        starts=[];mc_calls=[];markers=[];clock=[0.];original_increment=rgd.criterion_increment
        def increment(*args):
            result=original_increment(*args)
            if len(starts)<5:clock[0]=451.
            return result
        def fixture(config,rng):
            marker=float(rng.random());markers.append(marker)
            x=dict(self.inputs,synthetic_rng_marker=np.array([marker]))
            return {'mean_inputs':x,'noise':1.0,'power':100.0,'phi0':self.phi.copy()}
        def mc(config,U,noise,states,*args,**kwargs):
            mc_calls.append(True)
            return ({name:[1.0]*1000 for name in states},
                    {name:np.zeros((16,16)) for name in states})
        def phase_starts(phi,seed,U):return [phi.copy(),phi.copy()]
        with patch.object(final_entry,'within_data_root',lambda p:p), \
             patch.object(final_entry,'source_hashes',lambda paths:{'synthetic':'source'}), \
             patch.object(final_entry,'unchanged',lambda hashes:True), \
             patch.object(final_entry,'sample_scenario',fixture), \
             patch.object(ensemble,'NAMES',('TwoStage',)), \
             patch.object(ensemble,'start_phases',phase_starts), \
             patch.object(ensemble,'expected_projector_square',return_value=self.P), \
             patch.object(rgd,'criterion_increment',increment), \
             patch.object(final_entry.time,'perf_counter',lambda:clock[0]), \
             patch.object(paired_mc_resume,'paired_draws',mc),contextlib.redirect_stdout(io.StringIO()):
            for _ in range(100):
                try:
                    clock[0]=0.
                    resumed=final_entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                                            batch_started_perf=0.)
                    break
                except PhaseCheckpointYield as event:
                    starts.append(event)
                    self.assertEqual(mc_calls,[],'an unfinished start must not enter Monte Carlo')
                    checkpoint=Path(event.checkpoint_path)
                    self.assertTrue(checkpoint.is_file())
                    self.assertEqual(__import__('hashlib').sha256(checkpoint.read_bytes()).hexdigest(),event.checkpoint_sha256)
                    self.assertEqual(event.case_u,1);self.assertEqual(event.case_beta,20)
                    self.assertFalse((checkpoint.parent/'writer.lock').exists())
            else:self.fail('synthetic controlled checkpoints did not finish')
            clock[0]=0.
            baseline=final_entry.run(scene,False,self.root/'baseline',phase_squared_tolerance=1e-12,batch_started_perf=0.)
        self.assertGreater(len(starts),2)
        self.assertTrue(all(marker==markers[0] for marker in markers),'fixture RNG changed across process resumes')
        self.assertEqual(len(mc_calls),2)
        resumed_rows=resumed['cases'][0]['schemes']['TwoStage']['all_start_records']
        baseline_rows=baseline['cases'][0]['schemes']['TwoStage']['all_start_records']
        for a,b in zip(resumed_rows,baseline_rows):
            self.assertEqual(a['start_id'],b['start_id'])
            self.assertEqual(a['history'],b['history'])
            self.assertEqual(a['initial_state'],b['initial_state'])
            self.assertEqual(a['final_state'],b['final_state'])
        self.keep=False


if __name__=='__main__':unittest.main()
