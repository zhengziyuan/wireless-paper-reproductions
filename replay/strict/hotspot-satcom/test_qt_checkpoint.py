"""Synthetic original QT vs accepted-iteration replay, no scientific run."""
import base64
import contextlib
import copy
import io
import json
import shutil
import unittest
import uuid
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch
import numpy as np
import statistical
import statistical_ensemble as ensemble
import run_statistical_final_ieee_defaults as entry
from qt_checkpoint import QTCheckpointStore,preflight_existing_qt
from twostage_phase_checkpoint import geometry_digest,PhaseCheckpointYield,PhaseStorageFailure,PhaseDeadlineBeforeInitialization


class QTCheckpointTests(unittest.TestCase):
    def setUp(self):
        self.base=fixture_root()/'case13-qt-checkpoint-synthetic-v1'
        self.base.mkdir(exist_ok=True);self.root=self.base/uuid.uuid4().hex;self.root.mkdir();self.keep=True
        self.assertEqual(self.root.resolve().parent,self.base.resolve())
        self.W=np.eye(16,dtype=complex);self.phi=np.ones(3,dtype=complex);self.P=np.array([1.])
        self.inputs={'direct_mean':np.ones((1,16)),'nhu_mean':np.ones((15,16))}
        self.f={'mean_inputs':self.inputs,'noise':1.,'power':100.,'phi0':self.phi}
        self.config={'reported':{'nhu_statistical_sinr_db':3},'tuned_not_reported':{
            'initialization_solver':'synthetic','solver':'synthetic','solver_options':{},
            'qt_max_iterations':5,'relative_tolerance':1e-4}}
        self.calls={'init':0,'qt':0}
        def moments(x,phi,no_ris=False):return np.zeros((1,16,16)),np.zeros((15,16,16)),None,None
        def evaluate(Q,Psi,W,noise):return {'total_power':16.,'sinr':np.ones(16)*3.,'hu_sum_rate':float(W[0,0].real)}
        def initialize(*args):self.calls['init']+=1;return self.W.copy()
        def update(Q,Psi,W,*args):
            self.calls['qt']+=1;previous=float(W[0,0].real)
            delta=1. if previous<1.5 else (0.5 if previous<2.4 else 1e-6)
            new=W.copy();new[0,0]+=delta
            return new,{'after':{'hu_sum_rate':float(new[0,0].real)},
                        'solver_diagnostics':{'constraint_max_relative_violation':0.},'qt_bound_max_violation':0.}
        patches=[patch.object(ensemble,'moments',moments),patch.object(ensemble,'evaluate',evaluate),
                 patch.object(statistical,'evaluate',evaluate),patch.object(ensemble,'active_qt_update',update),
                 patch.object(statistical,'active_qt_update',update),
                 patch.object(ensemble,'feasible_initialization',initialize),
                 patch.object(ensemble,'feasible_start',lambda Q,Psi,W,*args:(W,{'physical_feasibility_pass':True}))]
        for item in patches:item.start();self.addCleanup(item.stop)
    def tearDown(self):
        if not self.keep:
            self.assertEqual(self.root.resolve().parent,self.base.resolve());shutil.rmtree(self.root)
    def factory(self,trigger=None):
        def make(start_id,phi,P):
            class Controlled(QTCheckpointStore):
                def _append(inner,kind,payload):
                    result=super()._append(kind,payload)
                    if trigger is not None:trigger[0]=True
                    return result
            return Controlled(self.root/'qt',{'synthetic':True},
                geometry_digest(self.inputs,P,phi,1.,100.,start_id),{'runtime':'synthetic'},
                start_id,phi.shape,self.W.shape,5,1e-4)
        return make
    def test_resume_after_initial_and_every_accepted_iteration(self):
        baseline=ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P)
        baseline_calls=self.calls['qt'];self.calls={'init':0,'qt':0}
        for expected in ('initial','qt_accepted','qt_accepted','qt_accepted'):
            trigger=[False]
            with self.assertRaises(PhaseCheckpointYield) as caught:
                ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                       qt_store_factory=self.factory(trigger),phase_due=lambda:trigger[0])
            self.assertEqual(caught.exception.phase,expected)
        result=ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                      qt_store_factory=self.factory(),phase_due=lambda:False)
        for key in ('history','status','initial_state','final_state','checks'):
            self.assertEqual(result[key],baseline[key])
        self.assertEqual(self.calls['init'],1)
        self.assertEqual(self.calls['qt'],baseline_calls)
        self.assertEqual(baseline_calls,3)
        self.keep=False
    def test_deadline_stops_before_new_initialization_and_before_next_qt(self):
        with self.assertRaises(PhaseDeadlineBeforeInitialization):
            ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                   qt_store_factory=self.factory(),phase_due=lambda:True)
        self.assertEqual(self.calls,{'init':0,'qt':0})
        self.assertFalse((self.root/'qt'/'writer.lock').exists())
        trigger=[False]
        with self.assertRaises(PhaseCheckpointYield):
            ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                   qt_store_factory=self.factory(trigger),phase_due=lambda:trigger[0])
        with self.assertRaises(PhaseCheckpointYield) as paused:
            ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                   qt_store_factory=self.factory(),phase_due=lambda:True)
        self.assertEqual(paused.exception.iteration,0)
        self.assertEqual(self.calls,{'init':1,'qt':0})
        self.assertFalse((self.root/'qt'/'writer.lock').exists())
        self.keep=False
    def test_preflight_rejects_disabled_or_corrupt_chain(self):
        trigger=[False]
        with self.assertRaises(PhaseCheckpointYield):
            ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                   qt_store_factory=self.factory(trigger),phase_due=lambda:trigger[0])
        trigger=[False]
        with self.assertRaises(PhaseCheckpointYield):
            ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                   qt_store_factory=self.factory(trigger),phase_due=lambda:trigger[0])
        args=(self.root/'qt',{'synthetic':True},{'runtime':'synthetic'},0,self.phi.shape,self.W.shape,5,1e-4)
        with self.assertRaisesRegex(ValueError,'requires QT recovery mode'):preflight_existing_qt(*args,enabled=False)
        preflight_existing_qt(*args,enabled=True)
        path=self.root/'qt'/'event-00000001.json';value=json.loads(path.read_text(encoding='utf-8'))
        raw=value['payload']['W0']['bytes_hex'];value['payload']['W0']['bytes_hex']=raw[:-1]+('1' if raw[-1]!='1' else '2')
        path.write_text(json.dumps(value),encoding='utf-8')
        with self.assertRaisesRegex(ValueError,'chain mismatch'):preflight_existing_qt(*args,enabled=True)
        self.assertFalse((self.root/'qt'/'writer.lock').exists())
        self.keep=False

    def test_nonfinite_completed_qt_result_remains_failure_evidence(self):
        bad=self.W.copy();bad[0,0]=complex(float('nan'),1.)
        info={'after':{'hu_sum_rate':2.},'solver_diagnostics':{'constraint_max_relative_violation':0.},
              'qt_bound_max_violation':0.}
        with patch.object(ensemble,'active_qt_update',return_value=(bad,info)):
            with self.assertRaisesRegex(PhaseStorageFailure,'failure evidence retained'):
                ensemble.execute_start('NoRIS',self.config,self.f,self.phi,0,self.P,
                                       qt_store_factory=self.factory(),phase_due=lambda:False)
        failure=json.loads((self.root/'qt'/'failure-00000002.json').read_text(encoding='utf-8'))
        stored=failure['observed']['arguments'][0]
        self.assertTrue(failure['complete_observation']);self.assertFalse(failure['recoverable'])
        self.assertTrue(stored['nonfinite_present'])
        self.assertEqual(base64.b64decode(stored['ndarray_raw_base64']),bad.tobytes())
        self.assertTrue((self.root/'qt'/'writer.lock').exists())
        self.keep=False

    def test_final_entry_repeated_yield_matches_uninterrupted(self):
        scene=copy.deepcopy(self.config)
        scene['reported'].update(U=1,K=15,kappa_satellite_db=20,N=16,J=16,M=3)
        scene['tuned_not_reported'].update(seed=7,monte_carlo_realizations=1000,
                  ao_max_iterations=5,rgd_max_iterations=100,gradient_tolerance=1e-5)
        scene['geometry_contract']='synthetic'
        clock=[0.];target=['initial'];markers=[]
        def sample(scene,rng):markers.append(int(rng.integers(0,1000000)));return self.f
        def designs(scene,f,*args,qt_store_factory=None,phase_due=None,**kwargs):
            result=ensemble.execute_start('NoRIS',scene,f,self.phi,0,self.P,
                         qt_store_factory=qt_store_factory,phase_due=phase_due)
            return {'checks':result['checks'],'record':result}
        class Controlled(QTCheckpointStore):
            def _append(inner,kind,payload):
                result=super()._append(kind,payload)
                if kind==target[0]:clock[0]=451.
                return result
        patches=[patch.object(entry,'within_data_root',lambda p:p),
                 patch.object(entry,'scene_from_config',lambda config,u,b:copy.deepcopy(config)),
                 patch.object(entry,'source_hashes',lambda paths:{'synthetic':'source'}),
                 patch.object(entry,'unchanged',lambda hashes:True),
                 patch.object(entry,'sample_scenario',sample),patch.object(entry,'designs',designs),
                 patch.object(entry,'QTCheckpointStore',Controlled),
                 patch.object(entry.time,'perf_counter',lambda:clock[0])]
        with contextlib.ExitStack() as stack:
            for item in patches:stack.enter_context(item)
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            for kind in ('initial','qt_accepted','qt_accepted','qt_accepted'):
                clock[0]=0.;target[0]=kind
                with self.assertRaises(PhaseCheckpointYield) as caught:
                    entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                              batch_started_perf=0.,enable_qt_checkpoint=True)
                self.assertEqual((caught.exception.scheme,caught.exception.phase),('NoRIS',kind))
            clock[0]=0.;target[0]=None
            resumed=entry.run(scene,False,self.root/'resumed',phase_squared_tolerance=1e-12,
                              batch_started_perf=0.,enable_qt_checkpoint=True)
            clock[0]=0.
            baseline=entry.run(scene,False,self.root/'baseline',phase_squared_tolerance=1e-12,
                               batch_started_perf=0.,enable_qt_checkpoint=True)
        self.assertTrue(all(marker==markers[0] for marker in markers))
        a=resumed['cases'][0]['record'];b=baseline['cases'][0]['record']
        for key in ('history','status','initial_state','final_state','checks'):self.assertEqual(a[key],b[key])
        self.keep=False
