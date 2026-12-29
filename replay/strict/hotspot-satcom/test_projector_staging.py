"""Synthetic staged projector tests; no scientific scenario or real integration."""
import json
import tempfile
import unittest
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch
import numpy as np
import statistical
from projector_staging import ProjectorStageStore,ProjectorStageYield,ProjectorStageDeadline,advance_projector_stage
from twostage_phase_checkpoint import PhaseStorageFailure


class ProjectorStagingTests(unittest.TestCase):
    def setUp(self):
        base=fixture_root()/'synthetic-tests'
        base.mkdir(parents=True,exist_ok=True);self.tmp=tempfile.TemporaryDirectory(prefix='projector-test-',dir=base)
        self.root=Path(self.tmp.name);self.assertEqual(self.root.resolve().parent,base.resolve())
        self.f={'mean_inputs':{'nhu_mean':np.array([[1+1j,2+0j],[.5+0j,1-1j],[2+1j,.2+0j]]),
                              'nhu_variance':np.array([[.2,.1],[.1,.4],[.3,.5]])},
                'phi0':np.ones(3,dtype=complex),'noise':1.,'power':10.}
        self.context={'sha256':'a'*64};self.runtime={'synthetic':'runtime'}
        self.samples=0;self.integrations=[]
    def tearDown(self):self.tmp.cleanup()
    def store(self,*,contract=None,source_check=None):
        return ProjectorStageStore(self.root/'stage',self.context if contract is None else contract,
                                   self.runtime,1,20,2,3,source_check=source_check)
    def sample(self):
        self.samples+=1
        return self.f,{'state':1},{'state':2}
    def quadrature(self,fun,a,b,**kwargs):
        self.integrations.append((a,b,dict(kwargs)))
        return fun(0.),0.
    def advance(self,store,**kwargs):
        return advance_projector_stage(store,self.sample,allow_unguarded_synthetic=True,**kwargs)
    def test_every_boundary_resume_matches_original_order_bitwise(self):
        with patch.object(statistical,'quad_vec',self.quadrature):
            expected=statistical.expected_projector_square(self.f['mean_inputs'])
            self.assertEqual(len(self.integrations),3);self.integrations.clear()
            for kind,index in [('scenario',None),('projector',0),('projector',1),('projector',2)]:
                with self.assertRaises(ProjectorStageYield) as yielded:self.advance(self.store())
                self.assertEqual((yielded.exception.kind,yielded.exception.index),(kind,index))
                self.assertTrue(Path(yielded.exception.path).is_file())
                if kind=='projector':
                    saved=json.loads(Path(yielded.exception.path).read_text(encoding='utf-8'))
                    self.assertEqual(saved['schema'],'nhu-projector-v2')
                    self.assertEqual(saved['diagnostic']['quad_vec_error_estimate'],0.)
                    self.assertFalse(saved['diagnostic']['scientific_acceptance'])
                self.assertFalse((self.root/'stage'/'writer.lock').exists())
            result=self.advance(self.store())
        self.assertTrue(np.array_equal(result['P'],expected))
        self.assertEqual(result['P'].tobytes(),expected.tobytes())
        self.assertEqual(self.samples,1);self.assertEqual(len(self.integrations),3)
        self.assertTrue(all(a==0 and b==1 and kw=={'epsabs':1e-11,'epsrel':1e-11}
                            for a,b,kw in self.integrations))
        self.assertEqual(result['rng_before'],{'state':1});self.assertEqual(result['rng_after'],{'state':2})
    def test_deadline_does_not_start_next_quadrature(self):
        with self.assertRaises(ProjectorStageYield) as first:self.advance(self.store())
        with patch.object(statistical,'quad_vec',side_effect=AssertionError('quadrature started')):
            with self.assertRaises(ProjectorStageDeadline) as again:self.advance(self.store(),deadline=lambda:True)
        self.assertEqual((again.exception.kind,again.exception.index),('projector',0))
        self.assertTrue(Path(first.exception.path).exists())
        self.assertEqual(self.samples,1)
    def test_lock_partial_and_source_changes_fail_closed(self):
        folder=self.root/'stage';folder.mkdir();lock=folder/'writer.lock';lock.write_text('old lock',encoding='utf-8')
        with self.assertRaises(PhaseStorageFailure):self.advance(self.store())
        self.assertEqual(lock.read_text(encoding='utf-8'),'old lock')
        lock.unlink();partial=folder/'projector-0000.json.partial';partial.write_text('partial',encoding='utf-8')
        with self.assertRaises(PhaseStorageFailure):self.advance(self.store())
        self.assertTrue(partial.exists());self.assertTrue(lock.exists())
        lock.unlink();partial.unlink()
        with self.assertRaises(PhaseStorageFailure):self.advance(self.store(source_check=lambda:False))
        self.assertTrue(lock.exists());self.assertEqual(self.samples,0)
    def test_changed_input_or_context_rejected_before_next_integral(self):
        with patch.object(statistical,'quad_vec',self.quadrature):
            with self.assertRaises(ProjectorStageYield):self.advance(self.store())
            with self.assertRaises(ProjectorStageYield):self.advance(self.store())
        scenario=self.root/'stage'/'scenario.json';data=json.loads(scenario.read_text(encoding='utf-8'))
        raw=data['scenario']['mean_inputs']['nhu_mean']['$array']['bytes_hex']
        data['scenario']['mean_inputs']['nhu_mean']['$array']['bytes_hex']=('1' if raw[0]!='1' else '2')+raw[1:]
        scenario.write_text(json.dumps(data),encoding='utf-8')
        before=len(self.integrations)
        with self.assertRaises(PhaseStorageFailure):self.advance(self.store())
        self.assertEqual(len(self.integrations),before)
        self.assertTrue((self.root/'stage'/'writer.lock').exists())
        (self.root/'stage'/'writer.lock').unlink()
        with self.assertRaises(PhaseStorageFailure):self.advance(self.store(contract={'sha256':'b'*64}))
        self.assertTrue((self.root/'stage'/'writer.lock').exists())
    def test_unguarded_mode_requires_explicit_synthetic_opt_in(self):
        with self.assertRaisesRegex(ValueError,'unguarded'):
            advance_projector_stage(self.store(),self.sample)
        self.assertFalse((self.root/'stage').exists())
    def test_failed_trace_retains_quad_vec_estimate_without_accepted_projector(self):
        with self.assertRaises(ProjectorStageYield):self.advance(self.store())
        with patch.object(statistical,'quad_vec',return_value=(np.zeros((2,2),complex),0.125)):
            with self.assertRaisesRegex(PhaseStorageFailure,'failure evidence retained'):
                self.advance(self.store())
        failure=json.loads((self.root/'stage'/'failure-0000.json').read_text(encoding='utf-8'))
        self.assertFalse(failure['recoverable'])
        diagnostic=failure['observed']['exception_diagnostic']
        self.assertEqual(diagnostic['quad_vec_error_estimate'],0.125)
        self.assertFalse(diagnostic['original_trace_check_passed'])
        self.assertFalse((self.root/'stage'/'projector-0000.json').exists())
        self.assertTrue((self.root/'stage'/'writer.lock').exists())
