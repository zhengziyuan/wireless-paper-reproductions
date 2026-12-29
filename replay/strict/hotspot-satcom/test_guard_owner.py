import io
import json
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch

import guard_owner
from twostage_phase_checkpoint import TwoStagePhaseStore
from ao_phase_checkpoint import AOCheckpointStore


class GuardOwnerTests(unittest.TestCase):
    def setUp(self):
        base=fixture_root()/'synthetic-tests'
        base.mkdir(parents=True,exist_ok=True)
        self.temp=tempfile.TemporaryDirectory(prefix='owner-test-',dir=base)
        self.root=Path(self.temp.name)
        self.owner={'schema':'case13-guard-owner-v1','pid':os.getpid(),
            'creation_filetime':guard_owner.creation_filetime(),'token':'a'*64,
            'output':str(self.root/'out.json'),'checkpoint_root':str(self.root/'checkpoints'),
            'contract_sha256':'b'*64}
    def tearDown(self):self.temp.cleanup()
    def _module(self,owner):
        module=types.ModuleType('_case13_guard_owner');module.owner=owner;return module
    def test_owner_binds_real_process_paths_token_and_contract(self):
        with patch.dict(sys.modules,{'_case13_guard_owner':self._module(self.owner)}):
            self.assertEqual(guard_owner.required_owner(self.root/'out.json',self.root/'checkpoints'),self.owner)
        for key,bad in [('pid',self.owner['pid']+1),('creation_filetime',0),('token','bad'),
                        ('output',str(self.root/'different.json')),('checkpoint_root',str(self.root/'other')),
                        ('contract_sha256','z'*64),('schema','invalid')]:
            changed=dict(self.owner);changed[key]=bad
            with self.subTest(key=key),patch.dict(sys.modules,{'_case13_guard_owner':self._module(changed)}):
                with self.assertRaises(ValueError):guard_owner.required_owner(self.root/'out.json',self.root/'checkpoints')
    def test_pipe_ack_binds_lock_scheme_start_token_and_context(self):
        packet={'schema':'case13-lock-authorized-v1','token':self.owner['token'],'scheme':'AO',
                'start_id':1,'lock_path':str(self.root/'writer.lock'),'checkpoint_context_sha256':'d'*64}
        def check(data):
            stdin=types.SimpleNamespace(buffer=io.BytesIO(data))
            with patch.object(sys,'stdin',stdin):
                return guard_owner.await_authorization(self.owner,'AO',1,self.root/'writer.lock','d'*64)
        check((json.dumps(packet)+'\n').encode())
        for key,bad in [('schema','bad'),('token','e'*64),('scheme','TwoStage'),('start_id',2),
                        ('lock_path',str(self.root/'other.lock')),('checkpoint_context_sha256','f'*64)]:
            altered=dict(packet);altered[key]=bad
            with self.subTest(key=key),self.assertRaises(ValueError):check((json.dumps(altered)+'\n').encode())
        for payload in (b'',b'{}',b'x'*8193):
            with self.assertRaises(ValueError):check(payload)
    def test_both_stores_retain_lock_if_authorization_or_lock_verification_fails(self):
        constructors=[
            lambda p:TwoStagePhaseStore(p,{},'g',{},0,(1,),(1,1),5,guard_owner=self.owner),
            lambda p:AOCheckpointStore(p,{},'g',{},0,(1,),(1,1),5,5,1e-5,1e-5,guard_owner=self.owner)]
        for i,make in enumerate(constructors):
            with self.subTest(store=i):
                store=make(self.root/str(i))
                with patch.object(guard_owner,'await_authorization',side_effect=ValueError('guard EOF')):
                    with self.assertRaisesRegex(ValueError,'guard EOF'):store.acquire()
                lock=store.root/'writer.lock'
                retained=json.loads(lock.read_text(encoding='utf-8'))
                self.assertEqual(retained['owner'],self.owner)
                self.assertEqual(retained['start_id'],0)
                lock.write_text('changed',encoding='utf-8')
                with self.assertRaisesRegex(ValueError,'retained for review'):store.release()
                self.assertEqual(lock.read_text(encoding='utf-8'),'changed')


if __name__=='__main__':unittest.main()
