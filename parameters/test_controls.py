"""Confirm parameter semantics and reject specific in-memory source changes."""
import argparse
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / 'replay'


class ParameterTests(unittest.TestCase):
    replay = DEFAULT

    @classmethod
    def setUpClass(cls):
        cls.functions = {key: runpy.run_path(str(HERE / key / 'index.py'))['settings']
                         for key in ('hotspot', 'communication', 'sensing')}

    def reject(self, key, reader, filename, mutate, label):
        fn = self.functions[key]
        normal = fn.__globals__[reader]
        seen = []

        def changed(path):
            rows = normal(path)
            if path.name == filename:
                mutate(rows)
                seen.append(path.name)
            return rows

        with patch.dict(fn.__globals__, {reader: changed}):
            with self.assertRaisesRegex(ValueError, label):
                fn(self.replay)
        self.assertEqual([filename], seen)

    def test_hotspot_budget(self):
        rows = self.functions['hotspot'](self.replay)
        t = {r['panel']:r for r in rows if r['figure']==10 and r['method']=='AO' and
             int(r['users'])==1 and int(r['satellite_K_dB'])==20}
        self.assertEqual(set(t), {'common', 'requested'})
        self.assertAlmostEqual(float(t['requested']['threshold_linear']), 10**.3)
        self.assertEqual(int(t['requested']['draws']), 0)
        self.assertEqual(int(t['common']['draws']), 1000)
        self.assertNotEqual(t['common']['admitted'], t['requested']['admitted'])
        self.assertEqual(sum(r['table_rows'] for r in rows), 2698)

    def test_bad_timer_sample_count(self):
        def damage(bank):
            bank['trials'][0]['n'] = 999
        self.reject('hotspot', 'read', 'duration.json', damage, 'timer repetitions')

    def test_missing_element(self):
        def damage(bank):
            bank['layouts'][6]['pos_array'].pop()
        self.reject('hotspot', 'read', 'instant-inputs.json', damage, 'geometry')

    def test_orientation_pair(self):
        rows = self.functions['communication'](self.replay)
        u, v = [r for r in rows if r['figure']==7]
        self.assertEqual((u['variant'], v['variant']), ('main', 'axis-control'))
        self.assertEqual((u['alternate_axis'], v['alternate_axis']), (v['case'], u['case']))
        self.assertNotEqual(u['first_rows'], v['first_rows'])

    def test_wrong_schedule_size(self):
        def damage(records):
            records[0]['scheduling_entries'] -= 1
        self.reject('communication', 'read', 'configurations.json', damage, 'schedule dimensions')

    def test_displaced_angle(self):
        def damage(records):
            records[0]['azimuth_deg'] = '-89.125'
        self.reject('communication', 'data', 'comm-07.csv', damage, 'angle grid')

    def test_optimized_equal_sizes(self):
        rows = self.functions['sensing'](self.replay)
        equal = [r for r in rows if not r['geometric_defined']]
        self.assertEqual([(r['figure'],r['available_slots'],r['design']) for r in equal],
                         [(11,1,'optimized')]*2 + [(12,1,'optimized')]*2)
        self.assertEqual(sum(r['table_rows'] for r in rows), 725)
        self.assertEqual({r['trial_base'] for r in rows if r['trial']!=''}, {0,1})

    def test_wrong_label(self):
        def damage(rows):
            rows[0]['design'] = 'geometric'
        self.reject('sensing', 'data', 'echo-12.csv', damage, 'mislabeled design')

    def test_wrong_power_scale(self):
        def damage(rows):
            rows[0]['p'] = '0'
        self.reject('sensing', 'data', 'comparison.csv', damage, 'incidence')

    def test_wrong_geometry_counts(self):
        def damage(rows):
            rows[0]['geo_used'] = '0'
        self.reject('sensing', 'data', 'settings.csv', damage, 'primary schedule')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, default=DEFAULT)
    options, rest = parser.parse_known_args()
    ParameterTests.replay = options.replay
    unittest.main(argv=['test_controls.py', *rest])
