"""Static cross-panel tests. No numerical solver, data mutation or file output."""
import argparse
from decimal import Decimal as D
from pathlib import Path
import runpy
import unittest


SOURCE = runpy.run_path(str(Path(__file__).with_name('index.py')))


class Parameters(unittest.TestCase):
    replay = SOURCE['DEFAULT_REPLAY']

    @classmethod
    def setUpClass(cls):
        cls.records = SOURCE['collect'](cls.replay)
        SOURCE['verify_table'](cls.records, Path(__file__).with_name('settings.csv'))

    def select(self, **attrs):
        return [r for r in self.records if all(r[k] == v for k, v in attrs.items())]

    def test_common_design(self):
        for code, figs in [('M040', [4, 6, 11, 12]), ('M060', [5, 7, 11, 12])]:
            rows = self.select(case=code, method='AP-AO')
            self.assertEqual([r['figure'] for r in rows], figs)
            self.assertEqual({r['gt_cap_W'] for r in rows}, {D('1.9492002582e-14')})
            self.assertEqual({r['total_cap_W'] for r in rows}, {150})
            self.assertEqual({r['cells_per_RIS'] for r in rows}, {25})
            self.assertEqual([r['users_basis'] for r in rows],
                             ['confirmed', 'extended', 'extended', 'extended'])
            self.assertEqual(rows[-1]['metric'], 'sum_bit/s/Hz')

    def test_factor_sweeps(self):
        for f in (8, 9, 10):
            points = self.select(figure=f, method='MR-TTS-TS')
            self.assertEqual([int(v['x']) for v in points], list(range(-12, 31, 3)))
            self.assertNotIn(10, [v['ris_user_K_dB'] for v in points])
        zero, = self.select(figure=3, x='0', method='AP-NoRIS')
        self.assertEqual((zero['per_leo_W'], zero['leo_K_dB'], zero['ris_user_K_dB']), (1, 0, 0))

    def test_architectures(self):
        for f, amount in ((11, 5), (12, 3)):
            rows = self.select(figure=f, method='AP-AO', x='0.11', leo_K_dB=20)
            self.assertEqual(len(rows), amount)
            self.assertTrue(all(r['tx_rows']*r['tx_cols']*r['leo_count'] == 48 for r in rows))
            self.assertEqual([(r['case'], r['solve_index']) for r in rows][:3],
                             [('M045', 45), ('S088', 208), ('S089', 209)])
            self.assertEqual(any(r['leo_lat_deg'] == '2.5' for r in rows), f == 11)

    def test_clock(self):
        self.assertEqual(len(self.select(figure=13, x_field='wall_median')), 24)
        curve, = self.select(case='M097', method='AP-AO')
        clock, = self.select(case='T0', method='AP-AO', x_field='cpu_median')
        self.assertEqual((curve['phase_trials'], clock['phase_trials']), (3, 1))
        for key in ('leo_K_dB', 'ris_user_K_dB', 'leo_count', 'limit_over_noise',
                    'per_leo_W', 'tx_rows', 'tx_cols', 'cells_per_RIS'):
            self.assertEqual(curve[key], clock[key])

    def test_wrong_units_or_branch_rejected(self):
        for k, v in [('x_unit', 'W'), ('limit_over_noise', '0.06 dB'), ('phase_trials', 9)]:
            data = self.records.copy()
            data[0] = dict(data[0], **{k: v})
            with self.assertRaisesRegex(ValueError, 'line 2$'):
                SOURCE['verify_table'](data, Path(__file__).with_name('settings.csv'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', type=Path, default=Parameters.replay)
    Parameters.replay = parser.parse_args().replay
    unittest.main(argv=['test_index.py'])
