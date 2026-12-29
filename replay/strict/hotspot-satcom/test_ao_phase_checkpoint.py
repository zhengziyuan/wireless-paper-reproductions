"""Synthetic AO QT/RGD/outer recovery; no paper scenario or solver run."""
import base64
import copy
import contextlib
import io
import json
import shutil
import unittest
import uuid
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch

import numpy as np
import rgd_spectral_controls as rgd
import statistical_ensemble as ensemble
import paired_mc_resume
import run_statistical_final_ieee_defaults as final_entry
from ao_phase_checkpoint import AOCheckpointStore,preflight_existing_ao
from twostage_phase_checkpoint import geometry_digest,PhaseCheckpointYield,PhaseStorageFailure


class AOCheckpointTests(unittest.TestCase):
    def setUp(self):
        self.base=fixture_root()/'case13-ao-checkpoint-synthetic-v1'
        self.base.mkdir(exist_ok=True)
        self.assertEqual(self.base.resolve().parent,fixture_root().resolve())
        self.root=self.base/uuid.uuid4().hex;self.root.mkdir();self.keep=True
        self.assertEqual(self.root.resolve().parent,self.base.resolve())
        self.phi=np.exp(1j*np.array([2.6,-2.4,1.2]));self.weights=np.array([1.,2.,0.7]);self.P=np.array([1.])
        self.W=np.eye(16,dtype=np.complex128);self.calls={'init':0,'qt':0,'grad':0}
        self.inputs={'direct_mean':np.ones((1,16)), 'nhu_mean':np.ones((15,16)), 'weights':self.weights}
        self.fixture={'mean_inputs':self.inputs,'noise':1.0,'power':100.0,'phi0':self.phi.copy()}
        self.config={'reported':{'nhu_statistical_sinr_db':3},'tuned_not_reported':{
            'initialization_solver':'synthetic','solver':'synthetic','solver_options':{},
            'ao_max_iterations':4,'qt_max_iterations':200,'relative_tolerance':1e-4,'rgd_max_iterations':100,'gradient_tolerance':1e-5}}
        def moments(x,phi,no_ris=False):
            Q=np.zeros((1,16,16));Q[0,0,0]=20+np.real(np.vdot(x['weights'],phi))
            return Q,np.zeros((15,16,16)),np.zeros((1,16)),None
        def evaluate(Q,Psi,W,noise):
            return {'total_power':16.,'sinr':np.ones(16)*3.,'hu_sum_rate':float(Q[0,0,0])}
        def initialize(*args):self.calls['init']+=1;return self.W.copy()
        def qt(Q,Psi,W,*args):
            self.calls['qt']+=1
            return W.copy(),{'solver_diagnostics':{'constraint_max_relative_violation':0.0},'qt_bound_max_violation':0.0}
        def gradient(x,phi,W,noise):
            self.calls['grad']+=1;w=x['weights']
            return float(20+np.real(np.vdot(w,phi))),1j*phi*np.imag(np.conj(phi)*w)
        def increment(x,old,new,W,noise):return float(np.real(np.vdot(x['weights'],new-old)))
        self.patches=[patch.object(ensemble,'moments',moments),patch.object(ensemble,'evaluate',evaluate),
            patch.object(ensemble,'feasible_initialization',initialize),
            patch.object(ensemble,'feasible_start',lambda Q,Psi,W,*args:(W,{'physical_feasibility_pass':True})),
            patch.object(ensemble,'active_qt_update',qt),patch.object(ensemble,'rate_value_gradient',gradient),
            patch.object(rgd,'rate_increment',increment)]
        for item in self.patches:item.start();self.addCleanup(item.stop)

    def tearDown(self):
        if not self.keep:
            self.assertEqual(self.root.resolve().parent,self.base.resolve());shutil.rmtree(self.root)

    def _factory(self,budget,trigger=None,target=None):
        def factory(start_id,phi,P):
            class Controlled(AOCheckpointStore):
                def _append(inner,kind,payload):
                    result=super()._append(kind,payload)
                    if trigger is not None and kind==target:trigger[0]=True
                    return result
            return Controlled(self.root/'ao',{'synthetic_contract':True},
                geometry_digest(self.inputs,P,phi,1.0,100.0,start_id),{'synthetic_runtime':True},
                start_id,phi.shape,self.W.shape,4,100,1e-4,1e-5,batch_budget=budget)
        return factory

    def test_nonfinite_qt_beam_and_diagnostics_are_retained_as_failure_bytes(self):
        beam=self.W.copy();beam[0,0]=complex(float('nan'),2)
        with patch.object(ensemble,'active_qt_update',return_value=(beam,
                {'solver_diagnostics':{'residual':float('inf')},'qt_bound_max_violation':0.})):
            with self.assertRaisesRegex(PhaseStorageFailure,'failure evidence retained'):
                ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                                       ao_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        failure=json.loads((self.root/'ao'/'failure-00000002.json').read_text(encoding='utf-8'))
        self.assertFalse(failure['recoverable']);self.assertTrue(failure['complete_observation'])
        arguments=failure['observed']['arguments']
        self.assertEqual(base64.b64decode(arguments[0]['ndarray_raw_base64']),beam.tobytes())
        self.assertTrue(arguments[0]['nonfinite_present'])
        self.assertIn('nonfinite_binary64_be_hex',arguments[1]['residual'])
        self.assertTrue((self.root/'ao'/'writer.lock').exists())
        self.assertFalse((self.root/'ao'/'event-00000002.json').exists())
        self.keep=False

    def test_solver_exception_retains_fixture_and_solver_attempts(self):
        error=RuntimeError('synthetic solver failure')
        error.fixture={'Q':np.array([complex(1,float('nan'))]),'Psi':np.array([2.]),'W0':self.W,
                       'noise':1.,'power':100.,'target':np.array([3.])}
        error.receipt={'attempts':[{'backend':'synthetic','status':'failed'}]}
        with patch.object(ensemble,'active_qt_update',side_effect=error):
            with self.assertRaisesRegex(PhaseStorageFailure,'failure evidence retained'):
                ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                                       ao_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        failure=json.loads((self.root/'ao'/'failure-00000002.json').read_text(encoding='utf-8'))
        fixture=failure['observed']['fixture']
        self.assertTrue(failure['complete_observation'])
        self.assertEqual(base64.b64decode(fixture['Q']['ndarray_raw_base64']),error.fixture['Q'].tobytes())
        self.assertEqual(failure['observed']['failure_receipt'],error.receipt)
        self.assertTrue((self.root/'ao'/'writer.lock').exists())
        self.keep=False

    def test_actual_armijo_exhaustion_retains_last_uncheckpointed_state(self):
        calls=[0]
        def forced_increment(*args):
            calls[0]+=1
            return 1.0 if calls[0]<=2 else -1.0
        with patch.object(rgd,'rate_increment',forced_increment):
            with self.assertRaisesRegex(PhaseStorageFailure,'failure evidence retained') as caught:
                ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                                       ao_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        raw_error=caught.exception.__cause__;observed=raw_error.rgd_failure
        failure=json.loads((self.root/'ao'/'failure-00000003.json').read_text(encoding='utf-8'))
        self.assertTrue(failure['complete_observation'])
        state=failure['observed']['rgd_failure']
        self.assertEqual(state['history_count'],3)
        self.assertEqual(state['backtracks'],60);self.assertEqual(state['search'],59)
        self.assertIsNone(failure['observed']['last_persisted_inner_iteration'])
        for key in ('phi','gradient','trial_phi','history'):
            self.assertEqual(base64.b64decode(state[key]['ndarray_raw_base64']),observed[key].tobytes())
        self.assertTrue((self.root/'ao'/'writer.lock').exists())
        self.keep=False

    def test_resume_across_initial_qt_rgd_and_outer_boundaries(self):
        baseline=ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P)
        baseline_qt=self.calls['qt'];self.calls={'init':0,'qt':0,'grad':0};signals=[]
        for kind in ('initial','qt_accepted','rgd_accepted','outer_accepted'):
            trigger=[False]
            # Force the first safe RGD checkpoint during (not only after) its loop.
            if kind=='rgd_accepted':
                original=rgd.rate_increment;counter=[0]
                def increment(*args):
                    counter[0]+=1
                    if counter[0]>=2:trigger[0]=True
                    return original(*args)
                context=patch.object(rgd,'rate_increment',increment)
            else:
                from contextlib import nullcontext
                context=nullcontext()
            with context:
                with self.assertRaises(PhaseCheckpointYield) as event:
                    ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                        ao_store_factory=self._factory({'written':0},trigger,kind),phase_due=lambda:trigger[0])
            self.assertEqual(event.exception.phase,kind)
            self.assertTrue(Path(event.exception.checkpoint_path).is_file())
            self.assertFalse((self.root/'ao'/'writer.lock').exists())
            signals.append(event.exception)
        resumed=ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                        ao_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        self.assertEqual(resumed['history'],baseline['history'])
        self.assertEqual(resumed['status'],baseline['status'])
        self.assertEqual(resumed['initial_state'],baseline['initial_state'])
        self.assertEqual(resumed['final_state'],baseline['final_state'])
        self.assertEqual(self.calls['init'],1);self.assertEqual(self.calls['qt'],baseline_qt)
        self.assertTrue(resumed['status']['converged'])
        self.keep=False

    def test_partial_event_and_changed_context_fail_closed(self):
        trigger=[False]
        with self.assertRaises(PhaseCheckpointYield):
            ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                ao_store_factory=self._factory({'written':0},trigger,'initial'),phase_due=lambda:trigger[0])
        folder=self.root/'ao';partial=folder/'event-00000002.json.partial'
        with partial.open('x',encoding='utf-8') as stream:stream.write('retained partial')
        with self.assertRaises(PhaseStorageFailure):
            ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                ao_store_factory=self._factory({'written':0}),phase_due=lambda:False)
        self.assertEqual(partial.read_text(encoding='utf-8'),'retained partial')
        self.assertTrue((folder/'writer.lock').is_file())
        self.keep=False

    def test_preflight_rejects_disabled_or_corrupt_chain_without_writer(self):
        for kind in ('initial','qt_accepted'):
            trigger=[False]
            with self.assertRaises(PhaseCheckpointYield):
                ensemble.execute_start('AO',self.config,self.fixture,self.phi,0,self.P,
                    ao_store_factory=self._factory({'written':0},trigger,kind),phase_due=lambda:trigger[0])
        folder=self.root/'ao';args=(folder,{'synthetic_contract':True},{'synthetic_runtime':True},
            0,self.phi.shape,self.W.shape,4,100,1e-4,1e-5)
        with self.assertRaisesRegex(ValueError,'requires the AO recovery mode'):
            preflight_existing_ao(*args,enabled=False)
        preflight_existing_ao(*args,enabled=True)
        initial=folder/'event-00000001.json';item=json.loads(initial.read_text(encoding='utf-8'))
        raw=item['payload']['W0']['bytes_hex'];item['payload']['W0']['bytes_hex']=raw[:-1]+('1' if raw[-1]!='1' else '2')
        initial.write_text(json.dumps(item),encoding='utf-8')
        with self.assertRaisesRegex(ValueError,'predecessor'):
            preflight_existing_ao(*args,enabled=True)
        self.assertFalse((folder/'writer.lock').exists())
        self.assertTrue((folder/'event-00000002.json').is_file())
        self.keep=False

    def test_final_entry_multiple_ao_yields_match_uninterrupted_synthetic_run(self):
        self.phi=np.exp(1j*np.resize(np.array([2.6,-2.4,1.2]),25))
        self.weights=np.resize(np.array([1.,2.,0.7]),25);self.inputs['weights']=self.weights
        scene={'scenario_variant':'final-IEEE-fig10-global-defaults-3dB-0dB-v1',
               'reported':{'U':1,'K':15,'kappa_satellite_db':20,'kappa_ground_db':0,
                           'nhu_statistical_sinr_db':3,'nhu_sinr_db':3,'N':16,'J':16,'M':25},
               'tuned_not_reported':dict(self.config['tuned_not_reported'],seed=7,monte_carlo_realizations=1000),
               'geometry_contract':'synthetic','initialization_ensemble':{'synthetic':True}}
        clock=[0.0];target=[None];markers=[];mc_calls=[];events=[];increment_calls=[0]
        def fake_clock():return clock[0]
        def fixture(config,rng):
            marker=float(rng.random());markers.append(marker)
            x=dict(self.inputs,synthetic_rng_marker=np.array([marker]))
            return {'mean_inputs':x,'noise':1.0,'power':100.0,'phi0':self.phi.copy()}
        class Controlled(AOCheckpointStore):
            def _append(inner,kind,payload):
                result=super()._append(kind,payload)
                if kind==target[0]:clock[0]=451.0
                return result
        def mc(config,U,noise,states,*args,**kwargs):
            mc_calls.append(True)
            return ({name:[1.0]*1000 for name in states},{name:np.zeros((16,16)) for name in states})
        original_increment=rgd.rate_increment
        def increment(*args):
            increment_calls[0]+=1
            if target[0]=='rgd_accepted' and increment_calls[0]>=2:clock[0]=451.0
            return original_increment(*args)
        with patch.object(final_entry,'within_data_root',lambda p:p), \
             patch.object(final_entry,'source_hashes',lambda paths:{'synthetic':'source'}), \
             patch.object(final_entry,'unchanged',lambda hashes:True), \
             patch.object(final_entry,'sample_scenario',fixture), \
             patch.object(final_entry,'AOCheckpointStore',Controlled), \
             patch.object(final_entry.time,'perf_counter',fake_clock), \
             patch.object(ensemble,'NAMES',('AO',)), \
             patch.object(ensemble,'start_phases',lambda phi,seed,U:[phi.copy(),phi.copy()]), \
             patch.object(ensemble,'expected_projector_square',return_value=self.P), \
             patch.object(paired_mc_resume,'paired_draws',mc), \
             patch.object(rgd,'rate_increment',increment),contextlib.redirect_stdout(io.StringIO()):
            for kind in ('initial','qt_accepted','rgd_accepted','outer_accepted'):
                clock[0]=0.0;target[0]=kind;increment_calls[0]=0
                with self.assertRaises(PhaseCheckpointYield) as caught:
                    final_entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                                    batch_started_perf=0.0,enable_ao_checkpoint=True)
                event=caught.exception;events.append(event)
                self.assertEqual(event.scheme,'AO');self.assertEqual(event.phase,kind)
                self.assertEqual(event.case_u,1);self.assertEqual(event.case_beta,20)
                self.assertTrue(Path(event.checkpoint_path).is_file())
                self.assertFalse((Path(event.checkpoint_path).parent/'writer.lock').exists())
                self.assertEqual(mc_calls,[],'AO yield must not enter Monte Carlo')
            clock[0]=0.0;target[0]=None
            resumed=final_entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                                    batch_started_perf=0.0,enable_ao_checkpoint=True)
            clock[0]=0.0
            baseline=final_entry.run(scene,False,self.root/'baseline',phase_squared_tolerance=1e-12,
                                     batch_started_perf=0.0,enable_ao_checkpoint=True)
        self.assertTrue(all(marker==markers[0] for marker in markers))
        self.assertEqual(len(mc_calls),2)
        for a,b in zip(resumed['cases'][0]['schemes']['AO']['all_start_records'],
                       baseline['cases'][0]['schemes']['AO']['all_start_records']):
            self.assertEqual(a['history'],b['history']);self.assertEqual(a['status'],b['status'])
            self.assertEqual(a['initial_state'],b['initial_state']);self.assertEqual(a['final_state'],b['final_state'])
        self.keep=False


if __name__=='__main__':unittest.main()
