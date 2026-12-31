"""Check public readings, archived findings, Monte Carlo replay and plot generation."""
import csv
import json
import unittest
import xml.etree.ElementTree as ET

import numpy as np

from charts import figures
from findings import summarize
from report import rows, REFERENCE
from replay import HERE, replay, iter_bank
from sampling import estimate


def read(name):
    return json.loads((HERE/name).read_bytes())


def table():
    with (HERE/'comparison.csv').open(newline='', encoding='utf8') as f:
        return list(csv.DictReader(f))


class ReleaseTests(unittest.TestCase):
    def test_figures(self):
        t = read('timings.json')
        self.assertEqual(len(t['current']), 3)
        self.assertEqual(len(t['prior']), 18)
        from grouped_time import check
        grouped = read('grouped.json')
        qa = check(grouped, t['current'])
        self.assertEqual(qa['groups'], 90)
        self.assertGreaterEqual(qa['minimum_observed_seconds'], .5)
        images = figures(table(), t['current'], t['prior'], grouped)
        self.assertEqual(len(images), 15)
        for name, data in images.items():
            self.assertEqual(data.encode(), (HERE/name).read_bytes())
            xml = ET.fromstring(data)
            self.assertTrue(xml.tag.endswith('svg'))
            self.assertEqual(data.count('http'), 1)

    def test_ordinates(self):
        a, b = table(), rows(REFERENCE)
        self.assertEqual(len(a), 1128)
        self.assertEqual(len(a), len(b))
        for old, now in zip(a, b):
            self.assertEqual(set(now), {k for k, v in old.items() if v})
            for k, value in now.items():
                if isinstance(value, str):
                    self.assertEqual(old[k], value)
                else:
                    self.assertAlmostEqual(float(old[k]), value, delta=5.e-12)

    def test_findings(self):
        summary = read('summary.json')
        new = summarize(rows(REFERENCE), REFERENCE.with_name('comparison.csv'))
        self.assertEqual(summary.keys(), new.keys())
        for lane in ('base', 'signed'):
            a = new['audit'][lane]
            self.assertEqual(a['cases'], 157)
            self.assertEqual(a['endpoints'], 109*14+48*7)
            self.assertEqual(a['uncertified'], summary['audit'][lane]['uncertified'])
            self.assertEqual(a['trials'], (109*3+48*2)*3)
            self.assertEqual(new['aspect']['validation']['checked'], 192)
            self.assertEqual(new['aspect']['sampled']['sinrs'], 1152)
            self.assertEqual(a['association_trials'], 4*109)
            self.assertEqual(a['paired_draws'], 1000)
            for g in new['differences']:
                r = new['differences'][g][lane]
                s = summary['differences'][g][lane]
                self.assertEqual(r.keys(), s.keys())
                for k in r:
                    self.assertAlmostEqual(r[k], s[k], delta=1.e-10)
        for key in ('ao_phase', 'diversity'):
            x, z = summary['coefficient_probe'][key], new['coefficient_probe'][key]
            self.assertEqual(x['evaluable'], z['evaluable'])
            self.assertLess(z['max_gap'], 1.e-5)
        self.assertEqual(summary['same_layout'], new['same_layout'])

    def test_samples(self):
        for lane, i in [('base', 29), ('signed', 109)]:
            row, = [r for r in iter_bank(lane) if r['id'] == i]
            sample, = [r for f in (HERE/'samples'/lane).glob('batch-*.json')
                       for r in json.loads(f.read_bytes()) if r['id'] == i]
            fresh = estimate(row)
            self.assertEqual(fresh.keys(), sample['methods'].keys())
            for key, data in fresh.items():
                ref = sample['methods'][key]
                self.assertEqual(data.keys(), ref.keys())
                for field in data:
                    np.testing.assert_allclose(data[field], ref[field], atol=2.e-8, rtol=1.e-7)

    def test_antenna_order(self):
        from aperture import Wide
        from geometry import Setup, links, location
        user = location(-2, 102)
        for cls, rows, columns in ((Wide, 4, 12), (Setup, 6, 8)):
            for off in (1.25, 2.5):
                sat = location(off, 100., 550000.)
                normal = -sat/np.linalg.norm(sat)
                a = (np.eye(3)-np.outer(normal, normal))[:, 0]
                a /= np.linalg.norm(a)
                b = np.cross(normal, a)
                ray = (user-sat)/np.linalg.norm(user-sat)
                for signed in (False, True):
                    cfg = cls(single=off, power=150, signed=signed)
                    d = links(cfg)['d'][0, 0].reshape(rows, columns)
                    dr = a@ray
                    dc = b@ray if signed else abs(b@ray)
                    np.testing.assert_allclose(d[1:], d[:-1]*np.exp(-20j*np.pi*dr), atol=1.e-11, rtol=0.)
                    np.testing.assert_allclose(d[:, 1:], d[:, :-1]*np.exp(-20j*np.pi*dc), atol=1.e-11, rtol=0.)

    def test_budget(self):
        from budget import verify
        report = verify()
        self.assertEqual(report['comparisons'], 440)
        self.assertLess(report['max_delta'], 1.e-6)

    def test_wide_samples(self):
        from aperture import load, Wide
        first = load()[0]
        fresh = estimate(first, make=Wide)
        old = read('aperture-samples.json')[0]['methods']
        for key in fresh:
            np.testing.assert_allclose(fresh[key]['sinr'], old[key]['sinr'], atol=2.e-8, rtol=1.e-7)

    def test_attribution(self):
        q = read('archive.json')
        self.assertLess(max(abs(x['old']-x['source']) for x in q['direct_tts']), .00039)
        block, = [b for b in q['history']['blocks'] if b['archive'] == 'B' and b['index'] == 2]
        self.assertLess(max(abs(x) for r in block['comparisons'] for x in r['errors']), .00016)
        for r in q['tts_attribution']:
            if 'adjustment' in r:
                self.assertGreater(r['replay']['gt'], r['level'])
                self.assertLessEqual(r['scaled']['gt'], r['level']+1.e-9)
                self.assertGreaterEqual(r['replay']['optimum'], r['scaled']['minimum']-1.e-8)

    def test_native(self):
        q = read('matlab-check.json')
        seen = set()
        for z in q['checks']:
            self.assertTrue(z['has_shared'])
            self.assertLess(max(z['shared']), 1.e-6)
            self.assertLess(max(z['standalone']), 5.e-4)
            self.assertEqual(z['points'], z['stop']-z['start'])
            for i in range(z['start'], z['stop']):
                self.assertNotIn((z['lane'], i), seen)
                seen.add((z['lane'], i))
        self.assertEqual(seen, {(k, i) for k in ('base', 'signed') for i in range(157)})
        x = read('matlab-standalone.json')
        self.assertEqual(x['methods'], 3724)
        self.assertEqual(x['aspect']['methods'], 192)
        self.assertLess(max(x['aspect']['standalone']), 5.e-4)
        entry = read('matlab-entry.json')
        self.assertEqual(entry['main']['points'], 314)
        self.assertEqual(entry['aperture']['points'], 96)
        self.assertEqual(entry['orientation']['cases'], 8)
        self.assertLess(entry['orientation']['row_error'], 1.e-11)
        self.assertLess(entry['orientation']['column_error'], 1.e-11)


if __name__ == '__main__':
    unittest.main()
