"""Portable replay and geometry regressions. No fresh 216-setting sweep."""
import csv
import io
import math
import unittest
import xml.etree.ElementTree as ET

import numpy as np

from propagate import COOP, HERE, channels, fields, layout, phase
from wave_solve import RUNS
from wave_report import artifacts, case
from wave_paths import finite, path_id
from wave_compare import PROFILES, held_tests, metrics
from clean_model import banks, settings
from clean_table import read
from angles import ap_objective, mr_objective, starts


def csv_rows(name):
    with (HERE/name).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def inventory():
    result = {}
    for profile in PROFILES:
        root = COOP/'updated' if profile == 'signed' else HERE/profile
        store = {}
        for file in sorted((root/'states').glob('*.json')):
            for row in read(file):
                cfg = settings(row['settings'])
                if cfg in store:
                    raise ValueError('repeated configuration')
                store[cfg] = row
        result[profile] = store
    return result


class WaveTests(unittest.TestCase):
    def test_cartesian(self):
        seen = set()
        for group, book in banks().items():
            for cfg in book:
                key = path_id(cfg)
                if key in seen:
                    continue
                seen.add(key)
                geom = layout(cfg, 'sphere')
                raw, _ = fields(cfg, 'sphere')
                exact, checks = finite(cfg)
                self.assertLess(checks['lr_rad'], .04)
                self.assertGreater(checks['ru_rad'], 10.)
                self.assertGreater(checks['min_incident_cosine'], 0.)
                for model in RUNS:
                    self.assertLess(checks[model+'_clearance_needed_m'], 10.)

                def compare(ray, change, prediction):
                    physical = phase(np.linalg.norm(ray+change, axis=-1))
                    self.assertLess(np.max(abs(physical-prediction)), 1.1e-5)

                for u, (p, q, v) in enumerate(zip(geom.ris, geom.rx, geom.user)):
                    compare(v-p, -q, raw['r'][u])
                    compare(p-geom.geo, q, raw['gr'][u]*exact['gr'][u])
                    compare(v-geom.geo, 0., raw['gd'][u])
                    for j, (s, t) in enumerate(zip(geom.leo, geom.tx)):
                        compare(v-s, -t, raw['d'][j, u]*exact['d'][j, u])
                        compare(geom.gt-s, -t, raw['t'][j]*exact['t'][j])
                        incident = np.outer(raw['a'][j, u], raw['b'][j, u])
                        compare(p-s, q[None, :, :]-t[:, None, :], incident*exact['incident'][j, u])
        self.assertEqual(len(seen), 13)

    def test_scalar_and_anchor(self):
        cfg = next(iter(banks()['multi']))
        old, _ = fields(cfg, 'signed')
        scalar, _ = fields(cfg, 'scalar')
        plane, _ = fields(cfg, 'plane')
        g = layout(cfg, 'sphere')
        for k in ('d', 'a', 'b', 'r', 't'):
            np.testing.assert_array_equal(old[k], scalar[k])
        for k in ('gd', 'gr', 'b'):
            np.testing.assert_allclose(plane[k], old[k].conj(), atol=1.e-11, rtol=0.)
        for u, (r, dst) in enumerate(zip(g.ris, g.user)):
            z = scalar['gr'][u, 0]*scalar['r'][u, 0]/scalar['gd'][u]
            distance = np.linalg.norm(r-g.geo)+np.linalg.norm(r-dst)-np.linalg.norm(dst-g.geo)
            self.assertLess(abs(z-phase(distance)), 6.e-6)
        centered = layout(cfg, 'center').rx
        np.testing.assert_allclose(centered[:, ::-1], -centered, atol=1.e-13)
        self.assertGreater(np.max(abs(g.rx[:, ::-1]+g.rx)), 1.)

    def test_transport_and_derivative(self):
        cfg = next(iter(banks()['multi']))
        (a, _), _ = channels(cfg, 'plane')
        (b, _), rotation = channels(cfg, 'sphere')
        z = starts(a, 2)
        y = z*rotation
        np.testing.assert_allclose(a.moments(z).h, b.moments(y).h, atol=1.e-11)
        np.testing.assert_allclose(a.moments(z).geo, b.moments(y).geo, atol=1.e-11)

        def gradient(f, v):
            d = np.cos(np.arange(v.size)).reshape(v.shape)
            d /= np.linalg.norm(d)
            step = 2.e-5
            diff = (f(v*np.exp(1j*step*d))[0]-f(v*np.exp(-1j*step*d))[0])/(2*step)
            _, derivative = f(v)
            adjoint = np.sum(derivative*d)
            self.assertLess(abs(diff-adjoint), 4.e-7*max(1., abs(adjoint)))

        gradient(ap_objective(b, b.d, 1), y[1])
        for fast in (False, True):
            p = np.ones((b.j, b.u))*.01
            gradient(mr_objective(b, p, fast, .3), y)

    def test_bank_and_graphics(self):
        regenerated = artifacts()
        reference = read(HERE/'audit.json')
        self.assertEqual(reference['rows'], 1360)
        self.assertEqual(len(regenerated['plots']), 11)
        rows = csv_rows('curves.csv')
        self.assertEqual(rows, list(csv.DictReader(io.StringIO(regenerated['curves']))))
        for group, k in (('multi', 960), ('single', 192)):
            self.assertEqual(reference['groups'][group]['endpoints'], k)
            self.assertEqual(regenerated['audit']['groups'][group]['missed_starts'],
                             reference['groups'][group]['missed_starts'])
        for name, svg in regenerated['plots'].items():
            self.assertEqual(svg, (HERE/name).read_text('utf8'))
            self.assertIn('SPHERICAL PHASE', svg)
            root = ET.fromstring(svg)
            self.assertTrue(root.tag.endswith('svg'))
            for item in root.iter():
                self.assertFalse(any(k.startswith('on') or 'href' in k for k in item.attrib))

    def test_control_values(self):
        bank = inventory()
        for profile in PROFILES:
            self.assertEqual(len(bank[profile]), 216)
            self.assertEqual(set(bank[profile]), set(bank['sphere']))
        values = {(r['case'], r['method']): r for r in csv_rows('refits.csv')}
        self.assertEqual(len(values), 1152)
        for cfg, row in bank['sphere'].items():
            for m in row['methods']:
                line = values[case(cfg, row), m]
                for profile in PROFILES:
                    point = bank[profile][cfg]['methods'][m]
                    score, total = metrics(point)
                    self.assertAlmostEqual(float(line[profile]), score, places=9)
                    self.assertAlmostEqual(float(line[profile+'_sum']), total, places=9)
        src = {(r['case'], r['method']): r for r in csv_rows('held.csv')}
        measured = {(r['case'], r['method']): r for r in csv_rows('long-links.csv')}
        self.assertEqual(set(values), set(src))
        self.assertEqual(set(values), set(measured))
        for key in values:
            r = src[key]
            self.assertAlmostEqual(float(r['plane']), float(r['compensated']), places=8)
            r = measured[key]
            self.assertLessEqual(float(r['scale'])*max(float(r['power_ratio']), float(r['gt_ratio'])), 1.+1.e-8)
            self.assertAlmostEqual(min(float(r[f'sinr_{i+1}']) for i in range(6)), float(r['minimum']), places=9)
        for i in (0, 35, 65, 119, 120, 121, 214, 215):
            cfg = list(bank['sphere'])[i]
            audit = dict(old_error=0., transport_error=0., field_error=0., dense_error=0.)
            for h, z in held_tests(cfg, bank, finite(cfg)[0], audit):
                key = h['case'], h['method']
                for sample, truth in ((h, src[key]), (z, measured[key])):
                    for k, v in sample.items():
                        if isinstance(v, str):
                            self.assertEqual(v, truth[k])
                        else:
                            self.assertTrue(math.isclose(v, float(truth[k]), rel_tol=1.e-7, abs_tol=1.e-7))
            self.assertLess(max(audit.values()), 1.e-6)
        matched = csv_rows('matched.csv')
        self.assertEqual(len(matched), 288)
        for r in matched:
            for key in (*PROFILES, 'exact_scaled'):
                label = key if r['figure'] == '11' else key+'_sum'
                source = values
                if key == 'exact_scaled':
                    source = measured
                    label = 'minimum' if r['figure'] == '11' else 'sum_rate'
                x, y = (float(source[(r[k], r['method'])][label]) for k in ('multi', 'single'))
                self.assertTrue(math.isclose(x/y, float(r[key]), rel_tol=1.e-10))

    def test_price_separation(self):
        from power import Problem, TOL
        from replay import decode
        from wave_prices import certify
        row = read(next((HERE/'sphere'/'states').glob('multi-000-*.json')))[0]
        pair, _ = channels(settings(row['settings']), 'sphere')
        method = 'MR-S-NoRIS'
        state, _, _, coeff = decode(row, pair, method)
        problem = Problem(state, state.mr(False))
        # Disturb only the dual prices, keeping the actual powers unchanged.
        t = np.arange(1., 7.)/21.
        rho = np.ones(4)/4.
        z = max(problem.fixed.fractions(t, rho)[0])
        upper = z/(1.-z)
        value = row['methods'][method]['value']
        bad = dict(value=value, t=t, rho=rho, v=coeff, lp=0, upper=upper, certified=False,
                   gap=(upper-value)/max(1., upper))
        self.assertGreater(bad['gap'], TOL)
        corrected = certify(problem, bad)
        self.assertTrue(corrected['certified'])
        self.assertLessEqual(corrected['gap'], TOL)
        self.assertAlmostEqual(corrected['value'], value, places=8)
        np.testing.assert_array_equal(corrected['v'], coeff)

    def test_overview(self):
        from impact import overview
        regenerated = overview((HERE/'paths.csv').read_text('utf8'), read(HERE/'contrast.json'))
        self.assertEqual(regenerated, (HERE/'impact.svg').read_text('utf8'))
        self.assertTrue(ET.fromstring(regenerated).tag.endswith('svg'))

    def test_reused_ris(self):
        from wave_transfer import draw, study, summarize
        text = (HERE/'transfer.csv').read_text('utf8')
        self.assertEqual(draw(text), (HERE/'transfer.svg').read_text('utf8'))
        _, summary = summarize(text)
        self.assertEqual(summary['rows'], 360)
        self.assertEqual(summary['wins'], read(HERE/'transfer.json')['wins'])
        self.assertLess(study(verify=True), 1.e-6)

    def test_orbital_power(self):
        from orbit_power import results
        data, _, _ = results(HERE, verify=True)
        report = read(HERE/'orbit.json')
        self.assertEqual(report['rows'], len(data))
        self.assertEqual(sum(report['violations_before'].values()), 1152)
        self.assertEqual(1152-report['violations_before']['neither'],
                         read(HERE/'contrast.json')['exact_legs']['clipped'])
        self.assertLess(max(r['dense_error'] for r in data), 1.e-6)

    def test_native(self):
        reports = read(HERE/'native.json')
        self.assertEqual(set(reports), set(RUNS))
        for k, z in reports.items():
            self.assertEqual(z['profile'], k)
            self.assertEqual((z['cases'], z['endpoints']), (216, 1152))
            self.assertLess(max(z['maxima']), 5.e-4)
            self.assertLess(z['orientation_error'], 1.e-6)

    def test_timing_controls(self):
        from wave_clocks import products
        from statistics import median
        clocks = products(read(HERE/'clocks.json'))
        for name, data in clocks.items():
            if name.endswith('.json'):
                continue
            self.assertEqual(data, (HERE/name).read_text('utf8'))
        costs = read(HERE/'adjacent-clocks.json')
        self.assertEqual(costs['steps'], 440)
        self.assertEqual(len(costs['batches']), 5)
        for i, key in enumerate(('wall', 'cpu')):
            values = []
            for row in costs['batches']:
                self.assertGreaterEqual(row[key+'_s'], .5)
                self.assertGreaterEqual(row['calls'], 1)
                self.assertTrue(math.isclose(row[key+'_s']/row['calls'], row['per_call'][i]))
                values.append(row['per_call'][i])
            self.assertAlmostEqual(median(values), costs[key+'_median_s'])

    def test_resource_plots(self):
        from wave_adjacent import products
        extra = products()
        self.assertEqual(len(extra), 8)
        count = 0
        for name, svg in extra.items():
            self.assertEqual(svg, (HERE/name).read_text('utf8'))
            tree = ET.fromstring(svg)
            if name.startswith('adjacent'):
                count += sum('data-cell' in item.attrib for item in tree.iter())
        self.assertEqual(count, 472)

    def test_adjacent(self):
        rows = csv_rows('adjacent.csv')
        self.assertEqual(len(rows), 472)
        self.assertEqual(sum(bool(r['prior_phase']) for r in rows), 440)
        controls = {(r['case'], r['scheme']): float(r['minimum']) for r in csv_rows('curves.csv')}
        previous = {}
        for r in rows:
            key = r['figure'], r['method']
            level = float(r['retained'])
            low = float(r['fresh'])
            self.assertEqual(low, controls[r['case'], r['method']])
            self.assertAlmostEqual(level, min(float(r[f'sinr_{j}']) for j in range(1, 7)), places=8)
            if key in previous:
                prior, score = previous[key]
                self.assertEqual(r['prior_phase'], prior)
                self.assertGreaterEqual(level, score-1.e-6*max(1., score))
                self.assertLess(float(r['dense_error']), 1.e-6)
                candidate = float(r['trial'])
                self.assertAlmostEqual(level, max(low, candidate), delta=2.e-9*max(1., level))
            previous[key] = r['selected_phase'], level


if __name__ == '__main__':
    unittest.main()
