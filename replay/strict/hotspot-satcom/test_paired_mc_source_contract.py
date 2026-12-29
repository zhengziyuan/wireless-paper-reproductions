"""Source-binding regressions for the two ensemble entry points; no runs."""
import contextlib
import io
import json
import unittest
import uuid
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
from unittest.mock import patch

import run_statistical_final_ieee_defaults as final_entry
import run_statistical_validated as legacy_entry
from run_support import checkpoint_contract,load_checkpoint


class EnsembleSourceContractTests(unittest.TestCase):
    def test_both_ensemble_entry_contracts_bind_the_paired_mc_source(self):
        for entry in (final_entry,legacy_entry):
            with self.subTest(entry=entry.__name__):
                self.assertIn('statistical_ensemble.py',entry.PATHS)
                self.assertIn('paired_mc_resume.py',entry.PATHS)

    def test_legacy_entry_keeps_five_argument_ensemble_call_compatible(self):
        seen=[]
        def fake_designs(scene,fixture,load_start,save_start,emit):
            seen.append((scene,fixture,load_start,save_start,emit))
            return {'checks':{key:True for key in legacy_entry.GATES}}
        config={'reported':{'U':1,'kappa_satellite_db':20},
                'tuned_not_reported':{'seed':3},'geometry_contract':'synthetic'}
        with patch.object(legacy_entry,'source_hashes',lambda paths:{name:'synthetic' for name in paths}), \
             patch.object(legacy_entry,'unchanged',lambda hashes:True), \
             patch.object(legacy_entry,'sample_scenario',lambda scene,rng:{'synthetic':True}), \
             patch.object(legacy_entry,'designs',fake_designs),contextlib.redirect_stdout(io.StringIO()):
            result=legacy_entry.run(config,False)
        self.assertEqual(len(seen),1)
        self.assertIn('paired_mc_resume.py',result['executed_source_hashes'])
        self.assertFalse(result['full_reproduction_pass'])

    def test_changed_paired_source_rejects_old_contract_without_overwriting_it(self):
        root=fixture_root()/'case13-source-contract-synthetic-v1'
        root.mkdir(exist_ok=True)
        self.assertEqual(root.resolve().parent,fixture_root().resolve())
        path=root/(uuid.uuid4().hex+'.json');scene={'synthetic':True};finished=False
        original=checkpoint_contract(scene,{'paired_mc_resume.py':'first-version'})
        changed=checkpoint_contract(scene,{'paired_mc_resume.py':'different-version'})
        try:
            with path.open('x',encoding='utf-8') as stream:
                json.dump({'contract':original,'case':{'marker':'preserve'}},stream)
            self.assertEqual(load_checkpoint(path,original)['case']['marker'],'preserve')
            with self.assertRaisesRegex(RuntimeError,'source/configuration mismatch'):
                load_checkpoint(path,changed)
            self.assertEqual(json.loads(path.read_text(encoding='utf-8'))['case']['marker'],'preserve')
            finished=True
        finally:
            if finished:
                self.assertEqual(path.resolve().parent,root.resolve())
                path.unlink()


if __name__=='__main__':unittest.main()
