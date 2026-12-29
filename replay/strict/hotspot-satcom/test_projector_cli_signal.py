"""Synthetic CLI stage outcomes; no scenario generation or numerical solver."""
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


class ProjectorCLISignalTests(unittest.TestCase):
    def test_scenario_stage_exit_75(self):self.exercise('yield')
    def test_soft_deadline_exit_76(self):self.exercise('deadline')
    def exercise(self,mode):
        base=fixture_root()/'hotspot-final-ieee-v1'
        base.mkdir(exist_ok=True);root=base/('synthetic-projector-cli-'+uuid.uuid4().hex);root.mkdir()
        self.assertEqual(root.resolve().parent,base.resolve());finished=False
        try:
            checkpoint=root/'synthetic-stage.json';checkpoint.write_text('{"synthetic":true}',encoding='utf-8')
            output=root/'result.json';work=Path(__file__).resolve().parent
            site=fixture_deps()
            script=work/'run_statistical_final_ieee_defaults.py'
            bootstrap="""
import runpy,sys
site,work,script,root,checkpoint,started,mode=sys.argv[1:]
sys.path.insert(0,site);sys.path.insert(0,work)
import guard_owner,projector_staging,run_support
guard_owner.required_owner=lambda *args:{'token':'d'*64,'contract_sha256':'a'*64}
run_support.checkpoint_contract=lambda *args:{'sha256':'a'*64}
def fake_advance(*args,**kwargs):
    if mode=='deadline':raise projector_staging.ProjectorStageDeadline('projector',0)
    raise projector_staging.ProjectorStageYield('scenario',None,checkpoint,'b'*64,'c'*64)
projector_staging.advance_projector_stage=fake_advance
sys.argv=[script,'--full-case','--case-u','1','--case-beta','20',
          '--output',root+'/result.json','--checkpoint-dir',root,
          '--require-guard-owner','--require-geometry-authorization','--enable-projector-staging',
          '--enable-qt-checkpoint','--enable-ao-checkpoint',
          '--phase-squared-tolerance','1e-12','--guard-start-perf',started]
runpy.run_path(script,run_name='__main__')
"""
            env=os.environ.copy();env['WIRELESS_REPRO_DATA_HOME']=str(fixture_root());env['TEMP']=str(root);env['TMP']=str(root)
            process=subprocess.run([sys.executable,'-I','-B','-c',bootstrap,str(site),str(work),str(script),
                        str(root),str(checkpoint),repr(time.perf_counter()),mode],
                        env=env,capture_output=True,text=True,timeout=60)
            self.assertEqual(process.returncode,75 if mode=='yield' else 76,msg=process.stderr)
            result=json.loads(output.read_text(encoding='utf-8'))
            self.assertEqual(result['scheme'],'Geometry-Projector')
            if mode=='yield':
                self.assertEqual((result['status'],result['stage_kind'],result['projector_index']),
                                 ('projector_stage_checkpointed','scenario',None))
                self.assertEqual(result['checkpoint_path'],str(checkpoint))
                self.assertEqual(result['checkpoint_sha256'],'b'*64)
            else:
                self.assertEqual((result['status'],result['stage_kind'],result['projector_index']),
                                 ('projector_stage_soft_deadline','projector',0))
                self.assertFalse(result['new_stage_accepted'])
            self.assertFalse(result['full_reproduction_pass']);finished=True
        finally:
            if finished:
                self.assertEqual(root.resolve().parent,base.resolve());shutil.rmtree(root)
