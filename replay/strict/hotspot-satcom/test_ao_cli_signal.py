"""AO CLI outcome shape only; synthetic checkpoint and no optimizer run."""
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


class AOCliSignalTest(unittest.TestCase):
    def test_ao_exit_75_is_distinct_and_retains_parent_iteration(self):
        base=fixture_root()/'hotspot-final-ieee-v1'
        base.mkdir(exist_ok=True)
        root=base/('synthetic-ao-cli-'+uuid.uuid4().hex);root.mkdir()
        self.assertEqual(root.resolve().parent,base.resolve())
        checkpoint=root/'synthetic-ao.json';output=root/'yield.json';finished=False
        try:
            checkpoint.write_text('{"synthetic_only":true}',encoding='utf-8')
            digest=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
            work=Path(__file__).resolve().parent
            site=fixture_deps()
            script=work/'run_statistical_final_ieee_defaults.py'
            bootstrap="""
import runpy,sys
site,work,script,root,checkpoint,digest,started=sys.argv[1:]
sys.path.insert(0,site);sys.path.insert(0,work)
import scenario_geometry,statistical_ensemble,guard_owner
# This test isolates the exception-to-exit-code mapping without a real worker.
guard_owner.required_owner=lambda *args: None
from twostage_phase_checkpoint import PhaseCheckpointYield
scenario_geometry.sample_scenario=lambda scene,rng:{'noise':1.0}
def fake_designs(*args,**kwargs):
    raise PhaseCheckpointYield('AO',1,7,checkpoint,digest,'synthetic-context',
                               phase='rgd_accepted',outer_iteration=2)
statistical_ensemble.designs=fake_designs
sys.argv=[script,'--full-case','--require-guard-owner','--case-u','1','--case-beta','20',
          '--output',root+'/yield.json','--checkpoint-dir',root,'--enable-ao-checkpoint',
          '--phase-squared-tolerance','1e-12','--guard-start-perf',started]
runpy.run_path(script,run_name='__main__')
"""
            env=os.environ.copy();env['WIRELESS_REPRO_DATA_HOME']=str(fixture_root());env['TEMP']=str(root);env['TMP']=str(root)
            process=subprocess.run([sys.executable,'-I','-B','-c',bootstrap,str(site),str(work),
                  str(script),str(root),str(checkpoint),digest,repr(time.perf_counter())],
                  env=env,capture_output=True,text=True,timeout=60)
            self.assertEqual(process.returncode,75,msg=process.stderr)
            receipt=json.loads(output.read_text(encoding='utf-8'))
            self.assertEqual((receipt['status'],receipt['scheme'],receipt['start_id']),
                             ('checkpoint_yielded','AO',1))
            self.assertEqual((receipt['phase'],receipt['outer_iteration'],receipt['accepted_iteration']),
                             ('rgd_accepted',2,7))
            self.assertEqual(receipt['checkpoint_path'],str(checkpoint))
            self.assertEqual(receipt['checkpoint_sha256'],digest)
            self.assertFalse(receipt['full_reproduction_pass']);finished=True
        finally:
            if finished:
                self.assertEqual(root.resolve().parent,base.resolve())
                shutil.rmtree(root)
