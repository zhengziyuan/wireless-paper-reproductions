"""Synthetic subprocess check of the real CLI yield handoff; no optimizer."""
import hashlib
import json
import os
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
import shutil
import subprocess
import sys
import time
import unittest
import uuid


class CliSignalTest(unittest.TestCase):
    def test_real_cli_emits_unique_disk_receipt_and_exit_75(self):
        data=fixture_root()/'hotspot-final-ieee-v1'
        data.mkdir(exist_ok=True)
        self.assertEqual(data.resolve().parent,fixture_root().resolve())
        root=data/('synthetic-cli-'+uuid.uuid4().hex);root.mkdir()
        self.assertEqual(root.resolve().parent,data.resolve())
        checkpoint=root/'synthetic-phase.json';output=root/'yield.json';finished=False
        try:
            with checkpoint.open('x',encoding='utf-8') as f:json.dump({'synthetic_only':True},f)
            digest=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
            work=Path(__file__).resolve().parent
            site=fixture_deps()
            script=work/'run_statistical_final_ieee_defaults.py'
            bootstrap='''
import runpy,sys
site,work,script,root,checkpoint,digest,started=sys.argv[1:]
sys.path.insert(0,site);sys.path.insert(0,work)
import scenario_geometry,statistical_ensemble,guard_owner
# This test isolates the exception-to-exit-code mapping without a real worker.
guard_owner.required_owner=lambda *args: None
from twostage_phase_checkpoint import PhaseCheckpointYield
scenario_geometry.sample_scenario=lambda scene,rng:{'noise':1.0}
def fake_designs(*args,**kwargs):
    raise PhaseCheckpointYield('TwoStage',0,5,checkpoint,digest,'synthetic-context')
statistical_ensemble.designs=fake_designs
sys.argv=[script,'--full-case','--require-guard-owner','--case-u','1','--case-beta','20',
          '--output',root+'/yield.json','--checkpoint-dir',root,
          '--phase-squared-tolerance','1e-12','--guard-start-perf',started]
runpy.run_path(script,run_name='__main__')
'''
            env=os.environ.copy();env['WIRELESS_REPRO_DATA_HOME']=str(fixture_root());env['TEMP']=str(root);env['TMP']=str(root)
            result=subprocess.run([sys.executable,'-I','-B','-c',bootstrap,str(site),str(work),str(script),
                                   str(root),str(checkpoint),digest,repr(time.perf_counter())],
                                  env=env,capture_output=True,text=True,timeout=60)
            self.assertEqual(result.returncode,75,msg=result.stderr)
            receipt=json.loads(output.read_text(encoding='utf-8'))
            self.assertEqual(receipt['status'],'checkpoint_yielded')
            self.assertEqual(receipt['case_U'],1);self.assertEqual(receipt['case_beta_db'],20)
            self.assertEqual(receipt['checkpoint_path'],str(checkpoint))
            self.assertEqual(receipt['checkpoint_sha256'],digest)
            self.assertEqual(receipt['checkpoint_context_sha256'],'synthetic-context')
            self.assertTrue(receipt['not_a_solver_failure']);self.assertFalse(receipt['full_reproduction_pass'])
            self.assertTrue(checkpoint.is_file());finished=True
        finally:
            # Only this newly created synthetic tree is removed after success.
            if finished:
                self.assertEqual(root.resolve().parent,data.resolve())
                shutil.rmtree(root)


if __name__=='__main__':unittest.main()
