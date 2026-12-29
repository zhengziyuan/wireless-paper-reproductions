import base64
import json
import tempfile
import unittest
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps
import numpy as np
from failure_evidence import MAX_FAILURE_BYTES,save_failure


class FailureEvidenceTests(unittest.TestCase):
    def test_full_case13_rgd_budget_history_and_state_fit_reserved_evidence(self):
        base=fixture_root()/'synthetic-tests'
        with tempfile.TemporaryDirectory(prefix='rgd-failure-test-',dir=base) as name:
            root=Path(name);self.assertEqual(root.resolve().parent,base.resolve())
            history=np.arange(100001,dtype=np.float64)
            observed={'rgd_failure':{'history':history,'phi':np.ones(25,dtype=np.complex128),
                       'gradient':np.ones(25,dtype=np.complex128),'trial_phi':np.ones(25,dtype=np.complex128)},
                       'W':np.eye(16,dtype=np.complex128)}
            result=save_failure(root/'full.json',{},'phase_rgd',RuntimeError('synthetic'),observed,{'written':0})
            self.assertTrue(result['complete_observation'])
            self.assertEqual(base64.b64decode(result['observed']['rgd_failure']['history']['ndarray_raw_base64']),
                             history.tobytes())
            self.assertLess((root/'full.json').stat().st_size,MAX_FAILURE_BYTES)

    def test_exact_complex_bytes_exclusive_and_explicit_oversize(self):
        base=fixture_root()/'synthetic-tests'
        base.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='failure-test-',dir=base) as name:
            root=Path(name);self.assertEqual(root.resolve().parent,base.resolve())
            error=RuntimeError('synthetic')
            value=np.array([complex(1,float('nan'))],dtype=np.complex128)
            path=root/'one.json';budget={'written':0}
            result=save_failure(path,{'synthetic':True},'qt',error,{'W':value},budget)
            self.assertFalse(result['recoverable']);self.assertTrue(result['complete_observation'])
            self.assertEqual(base64.b64decode(result['observed']['W']['ndarray_raw_base64']),value.tobytes())
            before=path.read_bytes()
            with self.assertRaises(FileExistsError):
                save_failure(path,{'synthetic':True},'qt',error,{'W':value},budget)
            self.assertEqual(path.read_bytes(),before)
            result=save_failure(root/'large.json',{},'qt',error,{'W':np.zeros(MAX_FAILURE_BYTES,dtype='u1')},budget)
            self.assertFalse(result['complete_observation'])
            self.assertTrue(result['omissions'])
            self.assertLess((root/'large.json').stat().st_size,MAX_FAILURE_BYTES)
