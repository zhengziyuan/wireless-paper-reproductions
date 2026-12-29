"""Synthetic snapshot/authorization tests; no real scenario or solver."""
import copy
import io
import json
import sys
import tempfile
import types
import unittest
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch
import numpy as np
import geometry_authorization as auth
import run_statistical_final_ieee_defaults as entry
import statistical_ensemble as ensemble
import statistical
import guard_owner
from projector_staging import ProjectorStageYield
from run_support import checkpoint_contract
from twostage_phase_checkpoint import PhaseStorageFailure


class GeometryAuthorizationTests(unittest.TestCase):
    def setUp(self):
        base=fixture_root()/'synthetic-tests'
        base.mkdir(parents=True,exist_ok=True);self.tmp=tempfile.TemporaryDirectory(prefix='geometry-test-',dir=base)
        self.root=Path(self.tmp.name);self.assertEqual(self.root.resolve().parent,base.resolve())
        self.contract={'sha256':'a'*64,'scene':'synthetic'};self.runtime={'runtime':'synthetic'}
        self.f={'mean_inputs':{'direct_mean':np.array([[1.+2.j,3.+4.j]])},
                'direct':np.array([[2.+0.j,3.+0.j]]),'cascade':np.ones((1,3,2),complex),
                'nhu':np.ones((1,2),complex),'phi0':np.ones(3,complex),'noise':1.,'power':2.,
                'geometry':{'hu_xy_m':np.array([[1.,2.]])}}
        self.P=np.eye(2,dtype=complex);self.phases=[np.ones(3,complex),np.array([1j,1.,-1.],complex)]
        self.before={'state':{'state':123}};self.after={'state':{'state':456}}
        self.owner={'token':'d'*64,'contract_sha256':'a'*64}
    def tearDown(self):self.tmp.cleanup()
    def make(self):
        return auth.create_snapshot(self.root/'snapshot.json',self.contract,self.runtime,1,20,self.f,
                                    self.P,self.phases,self.before,self.after,{'written':0})
    def test_snapshot_roundtrip_and_mutation_detection(self):
        gate=self.make();loaded=auth.load_snapshot(gate.path,self.contract,self.runtime,1,20)
        self.assertEqual(loaded.manifest,gate.manifest);self.assertEqual(loaded.snapshot_sha,gate.snapshot_sha)
        for key in ('direct','cascade','nhu','phi0'):
            self.assertEqual(loaded.f[key].tobytes(),self.f[key].tobytes())
        gate.check_start(1,self.phases[1])
        with self.assertRaisesRegex(ValueError,'projector changed'):gate.check_projector(self.P*2)
        gate.f['direct'][0,0]=99.
        with self.assertRaisesRegex(ValueError,'geometry changed'):gate.check()
    def test_maximum_declared_case_shapes_fit_bounded_snapshot(self):
        u,k,n,m=6,10,16,25
        ones=lambda shape:np.ones(shape,dtype=np.complex128)
        real=lambda shape:np.ones(shape,dtype=np.float64)
        f={'mean_inputs':{'direct_mean':ones((u,n)),'direct_variance':real((u,n)),
             'matrix_mean':ones((m,n)),'matrix_variance':real((m,n)),
             'ground_mean':ones((u,m)),'ground_variance':real((u,m)),
             'nhu_mean':ones((k,n)),'nhu_variance':real((k,n))},
           'direct':ones((u,n)),'cascade':ones((u,m,n)),'nhu':ones((k,n)),
           'phi0':ones((m,)),'noise':1.,'power':100.,'nhu_target':real((k,)),
           'geometry':{'hu_xy_m':real((u,2)),'nhu_xy_m':real((k,2)),'ris_xy_m':real((2,)),
                       'common_ground_pathloss_distance_m':400.}}
        gate=auth.create_snapshot(self.root/'maximum.json',self.contract,self.runtime,u,20,f,np.eye(n,dtype=complex),
                    [ones((m,)) for _ in range(u+1)],self.before,self.after,{'written':0})
        self.assertLess(gate.path.stat().st_size,auth.MAX_SNAPSHOT_BYTES)
        self.assertEqual(len(gate.manifest['per_start_geometry_sha256']),u+1)
    def test_ack_must_match_owner_case_snapshot_and_manifest(self):
        gate=self.make();out=io.BytesIO()
        ack={'schema':'case13-geometry-authorized-v1','token':self.owner['token'],
             'snapshot_sha256':gate.snapshot_sha,'manifest_sha256':gate.manifest_sha,
             'contract_sha256':self.contract['sha256'],'case_U':1,'case_beta_db':20}
        def execute(packet):
            stdin=types.SimpleNamespace(buffer=io.BytesIO((json.dumps(packet)+'\n').encode()))
            stdout=types.SimpleNamespace(buffer=out)
            with patch.object(sys,'stdin',stdin),patch.object(sys,'stdout',stdout):gate.request_authorization(self.owner)
        execute(ack)
        proposal=json.loads(out.getvalue().splitlines()[0])
        self.assertEqual(proposal['event'],'case13-geometry-proposal-v1')
        self.assertEqual(proposal['snapshot_sha256'],gate.snapshot_sha)
        self.assertFalse(proposal['manifest']['author_geometry_authenticated'])
        for key,bad in [('token','e'*64),('snapshot_sha256','0'*64),('manifest_sha256','f'*64),
                        ('contract_sha256','b'*64),('case_U',2),('case_beta_db',10)]:
            altered=dict(ack);altered[key]=bad
            with self.subTest(key=key),self.assertRaisesRegex(ValueError,'authorization mismatch'):execute(altered)
    def test_changed_geometry_rejected_before_any_start(self):
        gate=self.make();gate.f['cascade'][0,0,0]=7.
        with patch.object(ensemble,'execute_start',side_effect=AssertionError('solver started')):
            with self.assertRaisesRegex(PhaseStorageFailure,'geometry changed'):
                ensemble.designs({'tuned_not_reported':{'seed':1}},self.f,geometry_gate=gate)
    def test_entry_reuses_unapproved_snapshot_and_never_starts_design(self):
        scene={'reported':{'U':1,'K':1,'kappa_satellite_db':20,'N':2,'J':2,'M':3},
               'tuned_not_reported':{'seed':7,'qt_max_iterations':5,'rgd_max_iterations':5,
                 'ao_max_iterations':5,'gradient_tolerance':1e-5,'relative_tolerance':1e-4,
                 'monte_carlo_realizations':1000},'geometry_contract':'synthetic'}
        calls={'sample':0,'projector':0,'design':0}
        def sample(scene,rng):calls['sample']+=1;return copy.deepcopy(self.f)
        def projector(x):calls['projector']+=1;return self.P.copy()
        def designs(*args,**kwargs):calls['design']+=1;raise AssertionError('design started')
        output=types.SimpleNamespace(buffer=io.BytesIO());input_stream=types.SimpleNamespace(buffer=io.BytesIO(b'{}\n'))
        patches=[patch.object(entry,'within_data_root',lambda p:p),
          patch.object(entry,'scene_from_config',lambda config,u,b:copy.deepcopy(config)),
          patch.object(entry,'source_hashes',lambda paths:{'synthetic':'source'}),
          patch.object(entry,'unchanged',lambda hashes:True),patch.object(entry,'runtime_binding',lambda:self.runtime),
          patch.object(entry,'checkpoint_contract',lambda *args:self.contract),patch.object(entry,'sample_scenario',sample),
          patch.object(ensemble,'expected_projector_square',projector),patch.object(entry,'designs',designs),
          patch.object(sys,'stdin',input_stream),patch.object(sys,'stdout',output)]
        import contextlib
        with contextlib.ExitStack() as stack:
            for item in patches:stack.enter_context(item)
            for _ in range(2):
                input_stream.buffer.seek(0)
                with self.assertRaisesRegex(ValueError,'authorization mismatch'):
                    entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                              guard_owner=self.owner,enable_geometry_authorization=True)
        self.assertEqual(calls,{'sample':1,'projector':1,'design':0})

    def test_cached_start_and_mc_contracts_bind_first_authorized_snapshot(self):
        scene={'reported':{'U':1,'K':1,'kappa_satellite_db':20,'N':2,'J':2,'M':3},
               'tuned_not_reported':{'seed':7,'qt_max_iterations':5,'rgd_max_iterations':5,
                 'ao_max_iterations':5,'gradient_tolerance':1e-5,'relative_tolerance':1e-4,
                 'monte_carlo_realizations':1000},'geometry_contract':'synthetic'}
        hashes={'synthetic':'source'};base=copy.deepcopy(scene)
        base['verification_controls']={'phase_squared_magnitude_tolerance':1e-12,
            'tolerance_source':'caller_supplied_not_authenticated_as_paper_tolerance','runtime_binding':self.runtime}
        owner={'token':'d'*64,'contract_sha256':checkpoint_contract(base,hashes)['sha256']}
        counts={'sample':0,'design':0,'authorization':0};approve=[True]
        def sample(scene,rng):counts['sample']+=1;return copy.deepcopy(self.f)
        def authorize(gate,packet):
            counts['authorization']+=1
            if not approve[0]:raise ValueError('synthetic guard denied')
            gate.check()
        def designs(scene,f,load_start,save_start,emit,*,save_mc,geometry_gate,**kwargs):
            counts['design']+=1;geometry_gate.check()
            checks={k:True for k in entry.GATES}
            save_start('NoRIS',0,{'start_id':0,'scheme':'NoRIS','checks':checks.copy()})
            save_mc(100,{'next_draw':100})
            return {'checks':checks}
        patches=[patch.object(entry,'within_data_root',lambda p:p),
          patch.object(entry,'scene_from_config',lambda config,u,b:copy.deepcopy(config)),
          patch.object(entry,'source_hashes',lambda paths:hashes),patch.object(entry,'unchanged',lambda hashes:True),
          patch.object(entry,'runtime_binding',lambda:self.runtime),patch.object(entry,'sample_scenario',sample),
          patch.object(ensemble,'expected_projector_square',lambda x:self.P.copy()),
          patch.object(auth.GeometryGate,'request_authorization',authorize),patch.object(entry,'designs',designs),
          patch.object(entry,'gate_start',lambda record,*args:record),
          patch.object(entry,'gate_numerical_start',lambda record,**kwargs:record)]
        import contextlib
        with contextlib.ExitStack() as stack:
            for item in patches:stack.enter_context(item)
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                      guard_owner=owner,enable_geometry_authorization=True)
            case=self.root/'final-IEEE-fig10-3dB-0dB-v1'/'U1-beta20'
            paths=[case/'complete-case.json',case/'NoRIS-start0.json',case/'mc-after100.json']
            receipts=[json.loads(path.read_text(encoding='utf-8')) for path in paths]
            self.assertTrue(all(record['contract']==receipts[0]['contract'] for record in receipts))
            binding=receipts[0]['contract']['configuration']['verification_controls']['declared_geometry_binding']
            self.assertEqual(len(binding['per_start_geometry_sha256']),2)
            original=[path.read_bytes() for path in paths]
            approve[0]=False
            with self.assertRaisesRegex(ValueError,'guard denied'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                          guard_owner=owner,enable_geometry_authorization=True)
            approve[0]=True
            snapshot=case/'guarded-scenario-v1.json';value=json.loads(snapshot.read_text(encoding='utf-8'))
            field=value['scenario']['direct']['$array']['bytes_hex']
            value['scenario']['direct']['$array']['bytes_hex']=('0' if field[0]!='0' else '1')+field[1:]
            snapshot.write_text(json.dumps(value),encoding='utf-8')
            with self.assertRaisesRegex(RuntimeError,'Checkpoint source/configuration mismatch'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                          guard_owner=owner,enable_geometry_authorization=True)
            self.assertEqual([path.read_bytes() for path in paths],original)
            paths[0].unlink()  # This test's freshly created complete-case fixture only.
            with self.assertRaisesRegex(RuntimeError,'Checkpoint source/configuration mismatch'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                          guard_owner=owner,enable_geometry_authorization=True)
            self.assertEqual([path.read_bytes() for path in paths[1:]],original[1:])
            paths[1].unlink()  # Isolate the freshly created MC fixture.
            with self.assertRaisesRegex(RuntimeError,'Checkpoint source/configuration mismatch'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                          guard_owner=owner,enable_geometry_authorization=True)
            self.assertEqual(paths[2].read_bytes(),original[2])
            self.assertEqual(counts,{'sample':1,'design':1,'authorization':5})

    def test_unbound_existing_result_is_rejected_before_scenario(self):
        scene={'reported':{'U':1,'K':1,'kappa_satellite_db':20,'N':2,'J':2,'M':3},
               'tuned_not_reported':{'seed':7,'qt_max_iterations':5,'rgd_max_iterations':5,
                 'ao_max_iterations':5,'gradient_tolerance':1e-5,'relative_tolerance':1e-4,
                 'monte_carlo_realizations':1000},'geometry_contract':'synthetic'}
        case=self.root/'final-IEEE-fig10-3dB-0dB-v1'/'U1-beta20';case.mkdir(parents=True)
        old=case/'complete-case.json';old.write_text('{"synthetic":"old"}',encoding='utf-8')
        patches=[patch.object(entry,'within_data_root',lambda p:p),
          patch.object(entry,'scene_from_config',lambda config,u,b:copy.deepcopy(config)),
          patch.object(entry,'source_hashes',lambda paths:{'synthetic':'source'}),
          patch.object(entry,'runtime_binding',lambda:self.runtime),
          patch.object(entry,'checkpoint_contract',lambda *args:self.contract),
          patch.object(entry,'sample_scenario',side_effect=AssertionError('scenario started'))]
        import contextlib
        with contextlib.ExitStack() as stack:
            for item in patches:stack.enter_context(item)
            with self.assertRaisesRegex(PhaseStorageFailure,'lack the authorized geometry'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                          guard_owner=self.owner,enable_geometry_authorization=True)
        self.assertEqual(old.read_text(encoding='utf-8'),'{"synthetic":"old"}')

    def test_projector_staging_entry_yields_each_boundary_before_design(self):
        scene={'reported':{'U':1,'K':1,'kappa_satellite_db':20,'N':2,'J':2,'M':3},
               'tuned_not_reported':{'seed':7,'qt_max_iterations':5,'rgd_max_iterations':5,
                 'ao_max_iterations':5,'gradient_tolerance':1e-5,'relative_tolerance':1e-4,
                 'monte_carlo_realizations':1000},'geometry_contract':'synthetic'}
        f=copy.deepcopy(self.f)
        f['mean_inputs'].update(nhu_mean=np.array([[1.+1.j,2.+0.j]]),nhu_variance=np.array([[.1,.2]]))
        hashes={'synthetic':'source'};base=copy.deepcopy(scene)
        base['verification_controls']={'phase_squared_magnitude_tolerance':1e-12,
            'tolerance_source':'caller_supplied_not_authenticated_as_paper_tolerance','runtime_binding':self.runtime}
        owner={'token':'d'*64,'contract_sha256':checkpoint_contract(base,hashes)['sha256']}
        calls={'sample':0,'integral':0,'geometry_ack':0,'design':0,'writer_ack':0}
        def sample(scene,rng):calls['sample']+=1;return copy.deepcopy(f)
        def quad(fun,a,b,**kwargs):
            calls['integral']+=1;self.assertEqual(kwargs,{'epsabs':1e-11,'epsrel':1e-11})
            return fun(0.),0.
        def writer_ack(*args):calls['writer_ack']+=1
        def geometry_ack(gate,packet):calls['geometry_ack']+=1;gate.check()
        def designs(scene,f,*args,geometry_gate=None,**kwargs):
            calls['design']+=1;geometry_gate.check_start(0,f['phi0'])
            return {'checks':{key:True for key in entry.GATES}}
        patches=[patch.object(entry,'within_data_root',lambda p:p),
          patch.object(entry,'scene_from_config',lambda config,u,b:copy.deepcopy(config)),
          patch.object(entry,'source_hashes',lambda paths:hashes),patch.object(entry,'unchanged',lambda hashes:True),
          patch.object(entry,'runtime_binding',lambda:self.runtime),patch.object(entry,'sample_scenario',sample),
          patch.object(statistical,'quad_vec',quad),patch.object(guard_owner,'await_authorization',writer_ack),
          patch.object(auth.GeometryGate,'request_authorization',geometry_ack),patch.object(entry,'designs',designs)]
        import contextlib
        with contextlib.ExitStack() as stack:
            for item in patches:stack.enter_context(item)
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            with self.assertRaisesRegex(ValueError,'requires the guard owner'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,
                          enable_geometry_authorization=True,enable_projector_staging=True)
            with self.assertRaisesRegex(ValueError,'requires guarded QT and AO'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,guard_owner=owner,
                          enable_geometry_authorization=True,enable_projector_staging=True)
            for expected in [('scenario',None),('projector',0)]:
                with self.assertRaises(ProjectorStageYield) as caught:
                    entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,guard_owner=owner,
                              enable_geometry_authorization=True,enable_projector_staging=True,
                              enable_qt_checkpoint=True,enable_ao_checkpoint=True)
                self.assertEqual((caught.exception.kind,caught.exception.index),expected)
                self.assertEqual(caught.exception.case_u,1);self.assertEqual(caught.exception.case_beta,20)
                self.assertEqual(calls['design'],0);self.assertEqual(calls['geometry_ack'],0)
                if expected[0]=='scenario':
                    with self.assertRaisesRegex(PhaseStorageFailure,'requires its guarded recovery mode'):
                        entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,guard_owner=owner,
                                  enable_geometry_authorization=True)
            entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,guard_owner=owner,
                      enable_geometry_authorization=True,enable_projector_staging=True,
                      enable_qt_checkpoint=True,enable_ao_checkpoint=True)
            entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,guard_owner=owner,
                      enable_geometry_authorization=True,enable_projector_staging=True,
                      enable_qt_checkpoint=True,enable_ao_checkpoint=True)
            path=self.root/'final-IEEE-fig10-3dB-0dB-v1'/'U1-beta20'/'guarded-scenario-v1.json'
            snapshot=json.loads(path.read_text(encoding='utf-8'));value=snapshot['scenario']['direct']['$array']['bytes_hex']
            snapshot['scenario']['direct']['$array']['bytes_hex']=('0' if value[0]!='0' else '1')+value[1:]
            path.write_text(json.dumps(snapshot),encoding='utf-8')
            with self.assertRaisesRegex(PhaseStorageFailure,'differs from retained geometry snapshot'):
                entry.run(scene,False,self.root,phase_squared_tolerance=1e-12,guard_owner=owner,
                          enable_geometry_authorization=True,enable_projector_staging=True,
                          enable_qt_checkpoint=True,enable_ao_checkpoint=True)
        self.assertEqual(calls,{'sample':1,'integral':1,'geometry_ack':2,'design':1,'writer_ack':5})
