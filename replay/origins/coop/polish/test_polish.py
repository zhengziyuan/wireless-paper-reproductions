"""Small check built entirely from Figure 4 geometry and initial phases."""
import unittest
from judge import history, endpoint
from search import channels, METHODS, grid, need, recover, study


def miniature():
    [cfg] = [cfg for f, tag, cfg in grid() if f == 4 and tag == 'M035']
    ch = channels(cfg, 'sphere')[0][0]
    rows = list(study(['M035'], source=None, cap=3))
    need([q['method'] for q in rows] == list(METHODS), 'three independent policies')
    for row in rows:
        name = row['method']
        expected = {'own'} if name == 'AP-AO' else {'own', 'ap'}
        need(set(row['paths']) == expected and row['previous'] is None, 'first budget')
        for tag, attempt in row['paths'].items():
            info = history(row, tag)
            a = endpoint(ch, name, attempt['start'])
            b = endpoint(ch, name, attempt['end'])
            need(info['accepted'] <= 3 and a.g <= b.g+1.e-8, 'no loss from refinement')
    return ch, rows


class ColdCheck(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ch, cls.rows = miniature()

    def test_all_three_winners(self):
        for row in self.rows:
            ends = {k:v['end']['value'] for k,v in row['paths'].items()}
            self.assertEqual(max(ends.values()), ends[row['selected']])

    def test_changed_prices_rejected(self):
        for row in self.rows:
            q = dict(row['paths']['own']['start'], rho=[0.,0.,0.,0.])
            with self.assertRaises(ValueError):
                recover(self.ch, row['method'], q)

    def test_independent_differences(self):
        for row in self.rows:
            for stage in row['probes'].values():
                self.assertIn('dense', stage)
                for q in stage.values():
                    self.assertLess(q['absolute'], 5.e-7)
                    self.assertEqual([r['size'] for r in q['repriced']], [.001,.0001])


if __name__ == '__main__':
    unittest.main()
