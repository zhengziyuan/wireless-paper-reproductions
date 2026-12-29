"""Counterchecks for the offline, solver-free case13 verifier."""
import copy
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import verify_case13 as v


class EvidenceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x, cls.starts, cls.B, _ = v.inputs()
        cls.saved = v.read(v.HERE / 'python/AO-start0.json')

    def reject(self, callback):
        rec = copy.deepcopy(self.saved)
        callback(rec)
        with self.assertRaises(ValueError):
            v.trajectory('python', 'AO', 0, rec, self.x, self.starts, self.B)

    def test_every_saved_result(self):
        r = v.verify()
        self.assertEqual((len(r['starts']), r['qt_steps'], r['phase_endpoints']), (12, 60, 24))
        self.assertEqual((r['monte_carlo_values'], r['inaccurate_qt_steps']), (6000, 7))
        self.assertLess(r['monte_carlo_max_abs'], 1e-9)
        self.assertFalse(r['paper_pass'])
        self.assertFalse(r['differences']['NoRIS']['selected_id_equal'])
        self.assertTrue(all(not any(z['within_reading_allowance'].values())
                            for group in r['summary'].values() for z in group.values()))

    def test_negative_gradient(self):
        def change(r):
            g = r['events'][0]['phase']['gradient']
            g['real'] = [-x for x in g['real']]
            g['imag'] = [-x for x in g['imag']]
        self.reject(change)

    def test_missing_event(self):
        self.reject(lambda r: r['events'].pop(1))

    def test_wrong_start(self):
        self.reject(lambda r: r.update(start_id=1))

    def test_overpower(self):
        def change(r):
            r['events'][1]['W']['real'][3][2] += 20
        self.reject(change)

    def test_nonunit_phase(self):
        def change(r):
            r['events'][1]['phase']['phi']['imag'][0] += .05
        self.reject(change)

    def test_false_termination(self):
        self.reject(lambda r: r['stops'][-1].update(threshold=.1))
        self.reject(lambda r: r['stops'][0].update(iterations=0))
        self.reject(lambda r: r['stops'][-1].update(converged=False))

    def test_suppressed_warning(self):
        self.reject(lambda r: r['events'][2].update(solver_status='optimal'))

    def test_reordered_mc(self):
        rec = v.read(v.HERE / 'python/monte_carlo.json')['TwoStage']
        with self.assertRaisesRegex(ValueError, 'paired sample'):
            v.sample_check(np.asarray(rec['samples'])[::-1], np.eye(16), rec)

    def test_reference_legend(self):
        path = Path('hotspot-case13-fig10-comparison-v1/recorded-comparison.json')
        doc = v.read(v.TOOLS / path)
        doc['beta_s_linear'] = 20
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / path
            p.parent.mkdir()
            p.write_text(json.dumps(doc), encoding='utf8')
            with self.assertRaises(ValueError):
                v.reference(Path(tmp))

    def test_invalid_json_fields(self):
        for s in ['{"k":1,"k":2}', '{"k":NaN}', '{"k":1e309}']:
            with self.assertRaises(ValueError):
                json.loads(s, object_pairs_hook=v.pairs, parse_float=v.finite, parse_constant=v.finite)

    def test_independent_gradient_difference(self):
        # All 25 real coordinates at a nonstationary point, both objectives.
        p = self.starts[0]
        W = v.unpack(self.saved['initial_state']['W'])
        for flag, b in ((True, self.B), (False, W)):
            _, theta = v.phase_fg(self.x, p, b, flag)
            estimates = []
            for i in range(25):
                h = 1e-5
                plus, minus = p.copy(), p.copy()
                plus[i] *= np.exp(1j*h)
                minus[i] *= np.exp(-1j*h)
                estimates.append((v.phase_fg(self.x, plus, b, flag)[0] -
                                  v.phase_fg(self.x, minus, b, flag)[0]) / (2*h))
            np.testing.assert_allclose(estimates, theta, atol=2e-9, rtol=1e-7)


if __name__ == '__main__':
    unittest.main()
