"""Check labels and tick calibration offline, without a PDF reader."""
import json
import unittest
from pathlib import Path

from extract_reference import DOCUMENT, SOURCE, Y_LIMITS, keys, rates


class Vectors(unittest.TestCase):
    def test_eight_charts(self):
        z = json.loads(Path(__file__).with_name('vectors.json').read_text('utf8'))
        self.assertEqual(z['sha256'], DOCUMENT)
        self.assertEqual(z['source'], SOURCE)
        self.assertEqual(set(z['figures']), set(map(str, range(13, 21))))
        self.assertEqual(len({v['form_sha256'] for v in z['figures'].values()}), 8)
        total = 0
        for f, count in zip(range(13,21), [600]*4+[51,51,16,10], strict=True):
            v = z['figures'][str(f)]
            converted = rates(z, f)
            self.assertEqual(tuple(v['rates']), Y_LIMITS[f])
            self.assertEqual(set(converted), set(keys(f)))
            self.assertEqual(count, v['points'])
            for label, curve in converted.items():
                total += len(curve)
                self.assertTrue(all(v['rates'][0] <= value <= v['rates'][1] for value in curve))
                self.assertEqual(len(curve), 1 if label.endswith('_SCA') else count)
            endpoint = v['x_start'] + (count-1)*v['x_step']
            self.assertAlmostEqual(endpoint, {17:1.,18:.05,19:18,20:12}.get(f,600))
        self.assertEqual(total, 14864)
        self.assertAlmostEqual(rates(z, 13)['15dB_iid'][0], 9+(774.66-300)/180)
        self.assertAlmostEqual(rates(z, 18)['MRT_N6'][0], 5+(1463.11-307.5)*32/2152.5)
        self.assertAlmostEqual(rates(z, 20)['ZF_SCA'][0], 9+(2323.77-300)*28/2160)


if __name__ == '__main__':
    unittest.main()
