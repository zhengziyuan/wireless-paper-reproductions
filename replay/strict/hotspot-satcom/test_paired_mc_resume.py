"""Synthetic paired-sampling resume tests; not a paper simulation."""
import copy
import json
import unittest
import uuid
from pathlib import Path
from fixture_paths import fixture_root, fixture_deps

import numpy as np
from paired_mc_resume import paired_draws


class Interrupted(Exception):
    pass


def sample(config,rng):
    return {'direct':rng.standard_normal((1,16)),
            'nhu':rng.standard_normal((15,16)),
            'cascade':rng.standard_normal((1,16))}


def effective(direct,cascade,phi):
    return direct+phi[0]*cascade


def evaluate(hu,nhu,W,noise):
    return {'hu_sum_rate':float(np.sum(np.abs(hu@W[:,:1])**2)/(1+noise))}


def original(config,U,noise,states):
    """Independent verbatim structural baseline for the former runner loop."""
    t=config['tuned_not_reported']
    rng=np.random.default_rng(np.random.SeedSequence([int(t['seed']),int(U),271828]))
    samples={name:[] for name in states};rp={name:np.zeros((16,16)) for name in states}
    for _ in range(t['monte_carlo_realizations']):
        draw=sample(config,rng)
        for name,(phi,W,no_ris) in states.items():
            hu=draw['direct'] if no_ris else effective(draw['direct'],draw['cascade'],phi)
            samples[name].append(evaluate(hu,draw['nhu'],W,noise)['hu_sum_rate'])
            rp[name]+=abs(np.vstack((hu,draw['nhu']))@W)**2
    return samples,rp


class PairedResumeTests(unittest.TestCase):
    def setUp(self):
        self.config={'tuned_not_reported':{'seed':3309957,'monte_carlo_realizations':1000}}
        W=np.eye(16,dtype=np.complex128);phi=np.array([1j],dtype=np.complex128)
        self.states={'NoRIS':(phi.copy(),W.copy(),True),'AO':(phi.copy(),W.copy(),False)}

    def _run(self,**kwargs):
        return paired_draws(self.config,1,0.5,self.states,sample,effective,evaluate,**kwargs)

    def _checkpoint(self,boundary):
        saved=[]
        def hook(count,state):
            if count==boundary:
                saved.append(json.loads(json.dumps(state,allow_nan=False)))
                raise Interrupted
        with self.assertRaises(Interrupted):self._run(checkpoint_hook=hook)
        return saved[0]

    def test_full_paired_trajectory_and_resume_match_original_loop(self):
        expected_samples,expected_power=original(self.config,1,0.5,self.states)
        for snapshot in (None,self._checkpoint(100),self._checkpoint(300),self._checkpoint(900),self._checkpoint(1000)):
            with self.subTest(draw=None if snapshot is None else snapshot['next_draw']):
                samples,power=self._run(resume_state=snapshot)
                self.assertEqual(samples,expected_samples)
                for name in self.states:np.testing.assert_array_equal(power[name],expected_power[name])

    def test_incompatible_selected_design_noise_and_numpy_binding_rejected(self):
        state=self._checkpoint(100)
        for field in ('noise','numpy_version'):
            altered=copy.deepcopy(state);altered['binding'][field]='wrong'
            with self.subTest(field=field),self.assertRaises(ValueError):self._run(resume_state=altered)
        altered=copy.deepcopy(state);altered['binding']['schemes'][0]['W']['bytes_hex']='00'
        with self.assertRaises(ValueError):self._run(resume_state=altered)

    def test_signed_zero_change_in_selected_design_is_rejected(self):
        state=self._checkpoint(100)
        phi,W,no_ris=self.states['NoRIS'];changed=W.copy()
        changed.real[0,1]=-0.0
        self.states['NoRIS']=(phi,changed,no_ris)
        with self.assertRaises(ValueError):self._run(resume_state=state)

    def test_malformed_history_power_rng_and_budget_rejected(self):
        state=self._checkpoint(100)
        mutations=[lambda s:s.update(next_draw=True),lambda s:s['samples']['AO'].pop(),
                   lambda s:s['received_power_sums']['AO'][0].pop(),
                   lambda s:s.update(rng_state={'invalid':True}),lambda s:s.update(budget=999)]
        for mutate in mutations:
            altered=copy.deepcopy(state);mutate(altered)
            with self.subTest(mutation=mutate),self.assertRaises(ValueError):self._run(resume_state=altered)

    def test_e_drive_checkpoint_roundtrip_and_existing_partial_preservation(self):
        from final_ieee_exclusive_receipt import save_receipt_exclusive
        from final_ieee_paths import require_new_receipt,require_no_partial
        from run_support import load_checkpoint
        root=fixture_root()/'case13-mc-resume-synthetic-v1'
        root.mkdir(exist_ok=True)
        self.assertEqual(root.resolve().parent,fixture_root().resolve())
        token=uuid.uuid4().hex;path=root/(token+'.json');partial=root/(token+'.json.partial')
        contract={'synthetic_fixture':True}; finished=False
        def hook(count,state):
            if count==100:
                save_receipt_exclusive(require_new_receipt(path),{'contract':contract,'actual_mc':state})
                raise Interrupted
        try:
            with self.assertRaises(Interrupted):self._run(checkpoint_hook=hook)
            with self.assertRaises(FileExistsError):require_new_receipt(path)
            with partial.open('x',encoding='utf-8') as stream:stream.write('synthetic interrupted write')
            with self.assertRaises(FileExistsError):require_no_partial(path)
            self.assertEqual(partial.read_text(encoding='utf-8'),'synthetic interrupted write')
            partial.unlink()
            retained=load_checkpoint(require_no_partial(path),contract)['actual_mc']
            samples,power=self._run(resume_state=retained)
            expected_samples,expected_power=original(self.config,1,0.5,self.states)
            self.assertEqual(samples,expected_samples)
            for name in self.states:np.testing.assert_array_equal(power[name],expected_power[name])
            finished=True
        finally:
            # Remove only this test's fresh, individually named synthetic files.
            # Preserve all artifacts if any assertion fails.
            if finished:
                self.assertEqual(path.resolve().parent,root.resolve())
                path.unlink()


if __name__=='__main__':unittest.main()
