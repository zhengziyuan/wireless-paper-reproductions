"""Verify the full permutation tables and recompute two winners per receiver."""
from pathlib import Path
import sys
from hashlib import sha256
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from assignments import compare_all,permutations,evaluate,read_means,read,HERE,reference,reduce


class TestOrder(unittest.TestCase):
    def test_all(self):
        compare_all()
        for n in (4,6):
            q=read(HERE/f'summary-{n}.json')
            self.assertEqual(sha256(read_means(n).astype('<f8').tobytes()).hexdigest(),q['digest'])

    def test_receivers(self):
        for n in (4,6):
            rows=read_means(n)
            ix={0,len(rows)-1}
            ix.update(int(i) for i in rows.argmax(axis=0).ravel())
            for i in ix:
                fresh=evaluate(n,i,i+1)
                for lane in (0,1):
                    np.testing.assert_allclose(fresh['means'][0],rows[i,lane,:],atol=1e-8,rtol=0)

    def test_corrupt(self):
        n=4
        ref=reference(n)
        data=read_means(n)
        with self.assertRaisesRegex(ValueError,'ordered placements'):
            reduce(n,data[:-1],ref)
        data[125,0,1]+=.01
        with self.assertRaisesRegex(ValueError,'independent mean'):
            reduce(n,data,ref)


if __name__=='__main__':
    unittest.main()

