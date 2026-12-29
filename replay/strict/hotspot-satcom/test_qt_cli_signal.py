"""Real CLI checkpoint-yield shape using synthetic stubs only."""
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


class QTCliSignalTest(unittest.TestCase):
    def test_qt_exit_75_names_scheme_phase_and_iteration(self):
        self._exercise('NoRIS')
    def test_twostage_qt_exit_75_is_distinct_from_phase(self):
        self._exercise('TwoStage')
    def test_deadline_before_initialization_uses_distinct_exit(self):
        self._exercise('NoRIS',deadline=True)
    def _exercise(self,scheme,deadline=False):
        base=fixture_root()/'hotspot-final-ieee-v1'
        base.mkdir(exist_ok=True);root=base/('synthetic-qt-cli-'+uuid.uuid4().hex);root.mkdir()
        self.assertEqual(root.resolve().parent,base.resolve())
        checkpoint=root/'synthetic-qt.json';output=root/'yield.json';finished=False
        try:
            checkpoint.write_text('{"synthetic_only":true}',encoding='utf-8')
            digest=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
            work=Path(__file__).resolve().parent
            site=fixture_deps()
            script=work/'run_statistical_final_ieee_defaults.py'
            bootstrap="""
import runpy,sys
site,work,script,root,checkpoint,digest,started,scheme,mode=sys.argv[1:]
sys.path.insert(0,site);sys.path.insert(0,work)
import scenario_geometry,statistical_ensemble,guard_owner
# This test isolates the exception-to-exit-code mapping without a real worker.
guard_owner.required_owner=lambda *args: None
from twostage_phase_checkpoint import PhaseCheckpointYield,PhaseDeadlineBeforeInitialization
scenario_geometry.sample_scenario=lambda scene,rng:{'noise':1.0}
def fake_designs(*args,**kwargs):
    if mode=='deadline':raise PhaseDeadlineBeforeInitialization(scheme,0)
    raise PhaseCheckpointYield(scheme,0,7,checkpoint,digest,'synthetic-context',phase='qt_accepted')
statistical_ensemble.designs=fake_designs
sys.argv=[script,'--full-case','--require-guard-owner','--case-u','1','--case-beta','20',
          '--output',root+'/yield.json','--checkpoint-dir',root,'--enable-qt-checkpoint',
          '--phase-squared-tolerance','1e-12','--guard-start-perf',started]
runpy.run_path(script,run_name='__main__')
"""
            env=os.environ.copy();env['WIRELESS_REPRO_DATA_HOME']=str(fixture_root());env['TEMP']=str(root);env['TMP']=str(root)
            process=subprocess.run([sys.executable,'-I','-B','-c',bootstrap,str(site),str(work),str(script),
                       str(root),str(checkpoint),digest,repr(time.perf_counter()),scheme,'deadline' if deadline else 'yield'],
                       env=env,capture_output=True,text=True,timeout=60)
            self.assertEqual(process.returncode,76 if deadline else 75,msg=process.stderr)
            result=json.loads(output.read_text(encoding='utf-8'))
            if deadline:
                self.assertEqual((result['status'],result['scheme']),('soft_deadline_before_initialization',scheme))
                self.assertFalse(result['initialization_solver_started'])
                self.assertFalse(result['current_start_checkpoint_created'])
            else:
                self.assertEqual((result['status'],result['scheme'],result['phase'],result['accepted_iteration']),
                                 ('checkpoint_yielded',scheme,'qt_accepted',7))
                self.assertEqual(result['checkpoint_path'],str(checkpoint))
                self.assertEqual(result['checkpoint_sha256'],digest)
            self.assertFalse(result['full_reproduction_pass']);finished=True
        finally:
            if finished:
                self.assertEqual(root.resolve().parent,base.resolve());shutil.rmtree(root)
