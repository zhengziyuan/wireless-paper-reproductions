"""Integrity, pairing and failure tests for the three complete scans."""
import json
import unittest
from regimes import HERE, HISTORICAL, NEW, condition, decode, verify, verify_new, verify_source


def block(f, i):
    return json.loads((HERE / f'fig{f:02d}' / f'block-{i:02d}.json').read_text(encoding='utf8'))


class Scan(unittest.TestCase):
    def test_regenerate(self):
        from scan_case import replay
        for f, i in ((7, 841), (8, 833), (11, 1100)):
            q = replay(f,i)
            if f == 7:
                self.assertGreater(q['paired_mobile_maxima'][0], 7e-6)

    def test_complete(self):
        restored = {7: [40], 8: [45, 307, 616, 833, 904, 911, 1064], 11: []}
        for f in (7, 8, 11):
            record = verify(f)
            self.assertEqual(record['historical'], HISTORICAL[f])
            self.assertEqual(record['recovered_python_ordinals'], restored[f])
            self.assertFalse(record['paper_pass'])
            for k in ('stop_misses','saved_fails','gaps','violations','fixed_cap'):
                self.assertEqual(record['checks'][k], 0)
            for lang in ('python', 'matlab'):
                self.assertGreater(record['graphic_errors'][lang]['maximum_absolute_error'], 0)

    def test_shared_setting(self):
        # 20 dB and K = 100 denote the same factor. Compare *all* 100 original
        # records, with both terminal arrays and all per-method diagnostics.
        self.assertEqual(condition(7, 8)[:2],condition(11, 4)[:2])
        self.assertEqual(condition(7, 8)[-1],condition(11, 4)[-1])
        first = block(7,16)+block(7,17)
        second = block(11,8)+block(11,9)
        for g, (a,b) in enumerate(zip(first, second, strict=True)):
            self.assertEqual((a[0],b[0]),(800+g,400+g))
            self.assertEqual(a[1:],b[1:])
        self.assertGreater(first[41][2][0], 7e-6)

    def test_impossible_pair(self):
        row=block(7,16)[41]
        row[2][0]=0
        with self.assertRaisesRegex(ValueError,'draw maximum'):
            decode(row)

    def test_inconsistent_summary(self):
        row=block(8,17)[0]
        row[4][NEW.index('gap_ratio')]=1.001
        *_, d, pos=decode(row)
        with self.assertRaisesRegex(ValueError,'reported coordinate failures'):
            verify_new(d,pos,4)

    def test_duplicate_position(self):
        *_, d, pos=decode(block(11,17)[0])
        for lane in pos:
            for mode in lane:
                mode[1]=list(mode[0])
        with self.assertRaises(ValueError):
            verify_new(d,pos,8)

    def test_source_label(self):
        s=json.loads((HERE/'fig07'/'source.json').read_text(encoding='utf8'))
        s['readings'][0]['y'][1] += .01
        with self.assertRaisesRegex(ValueError,'source reading'):
            verify_source(7,s)


if __name__ == '__main__':
    unittest.main(verbosity=2)
