"""Offline tests. None of these tests reads the released solution bank."""
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

import run
from run_store import HERE, Workspace, MODES, load, save


class Checkpoints(unittest.TestCase):
    def test_dependencies(self):
        schedule = MODES['full'].schedule()
        self.assertEqual(len(schedule), 62)
        self.assertEqual(schedule['clock-6'], ('instant-11',))
        self.assertEqual(schedule['field-18'], ('admission',))
        self.assertEqual(set(schedule['result']), set(schedule)-{'result'})

    def test_safeguards(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / 'scratch'
            work = Workspace(root, 'sample')
            with self.assertRaises(FileExistsError):
                Workspace(root, 'sample')
            with self.assertRaises(ValueError):
                work.execute('field-17', lambda x: save(x / 'unused', {}))

            def interrupted(folder):
                save(folder / 'unfinished.json', {'uncommitted': True})
                raise InterruptedError

            with self.assertRaises(InterruptedError):
                work.execute('instant-11', interrupted)
            self.assertFalse(Workspace(root).done)
            work.execute('instant-11', lambda x: save(x / 'test.json', {'stage': 11}))
            self.assertEqual(set(Workspace(root).done), {'instant-11'})
            with self.assertRaises(ValueError):
                work.execute('instant-11', lambda x: None)
            save(root / 'instant-11' / 'extra.json', {'not_in_inventory': True})
            with self.assertRaises(ValueError):
                Workspace(root)

    def test_foreign_checkpoint(self):
        with tempfile.TemporaryDirectory() as d:
            first = Workspace(Path(d) / 'first', 'sample')
            second = Workspace(Path(d) / 'second', 'sample')
            first.execute('instant-11', lambda x: save(x / 'case.json', {'stage': 11}))
            for name in ('stage.json', 'case.json'):
                save(second.root / 'instant-11' / name, load(first.root / 'instant-11' / name))
            with self.assertRaises(ValueError):
                Workspace(second.root)


class Example(unittest.TestCase):
    def test_fresh_sample(self):
        with tempfile.TemporaryDirectory() as d:
            directory = str(Path(d) / 'new')
            work = run.main(['new', directory, '--only', 'instant-11'])
            self.assertEqual(set(work.done), {'instant-11'})
            self.assertFalse((work.root / 'result').exists())
            # Request each remaining stage explicitly and verify the completed checkpoint.
            for step in ('admission', 'clock-6', 'field-17', 'field-18', 'result'):
                work = run.main(['resume', directory, '--only', step])
            self.assertFalse(work.missing())
            report = work.root / 'result'
            q = load(report / 'summary.json')
            self.assertFalse(q['complete_budget'])
            self.assertEqual((q['instantaneous_settings'], q['statistical_settings']), (1, 2))
            self.assertEqual(q['measured_trials'], 6)
            self.assertEqual((q['draws'], q['starts'], q['evaluation']), (8, 2, 1000))
            self.assertLess(q['case13_upper_linear'], 10**.3)
            self.assertEqual(len(load(report / 'duration.json')['trials'][0]['trace']), 121)
            for name in q['figures']:
                xml = ET.parse(report / 'figures' / name)
                self.assertIn('SAMPLE ONLY', ''.join(xml.getroot().itertext()))
            for j, label in ((17, 'common'), (18, 'requested')):
                field = load(report / 'common-fields' / f'field-{j}.json')
                self.assertEqual(field['profile'], label)
                for scheme in field['designs'].values():
                    self.assertEqual(len(scheme['mc']['samples']), 1000)
                    self.assertGreaterEqual(min(scheme['sinr'][:-6]), field['target'] - 1.e-8)
            import channel
            self.assertEqual(channel.HERE, HERE.parent)


if __name__ == '__main__':
    unittest.main()
