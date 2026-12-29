"""Numerical and negative controls for the area and user-count data."""
import unittest
from area import anchor, check_case, directory, read, setting, source, verify, verify_fixed, COUNT, FIELDS, RELEASED
from area_case import replay


class Area(unittest.TestCase):
    def test_complete(self):
        for f in RELEASED:
            d=verify(f)
            self.assertEqual(d['paired_geometries'],COUNT[f])
            self.assertEqual(d['fixed_keys'],1200 if f==12 else 200)
            self.assertFalse(d['paper_pass'])
            self.assertEqual(sum(sum(d[k]) for k in ['fresh_designs_by_lane','wider_designs_by_lane',
                'earlier_paired_input_designs_by_lane']),COUNT[f]*4)

    def test_samples(self):
        for fig,ordinal in [(9,41),(9,1741),(10,0),(10,100),(10,899),(12,500),(12,1110)]:
            if fig not in RELEASED:
                continue
            self.assertEqual(replay(fig,ordinal)['case'],setting(fig,ordinal))

    def test_independent_recovery(self):
        d=directory(10)
        z=read(d/'recovery.json')
        self.assertFalse(z['producer_success'])
        t=z['producer']
        self.assertTrue(t['job_closed'] and t['all_job_processes_stopped'])
        self.assertEqual(t['stop_reason'],'time_limit')
        self.assertNotEqual(t['returncode'],0)
        q=z['independent_verification']
        self.assertTrue(q['source_timeout_preserved'])
        self.assertEqual(q['misses'],[])
        self.assertEqual((q['begin'],q['end'],q['samples']),(100,200,200000))
        data=read(d/'area-0100.json')+read(d/'area-0150.json')
        count=0
        for r,row in zip(q['records'],data,strict=True):
            self.assertEqual((r['ordinal'],r['input_fingerprint']),(row[0],row[1]))
            for j,m in enumerate(('MRT','ZF')):
                v=r['mode'][m]
                self.assertTrue(v['numerical_pass'] and v['first_stop'])
                self.assertLess(v['last_increase'],5e-5)
                self.assertEqual(v['terminal'],row[6][1][j])
                self.assertAlmostEqual(v['mean'],row[3][1][j],places=10)
                self.assertLess(v['sample_error'],2.73e-13)
                self.assertEqual(v['count'],4*row[7][FIELDS.index('sweeps')][2+j])
                count+=v['count']
        self.assertEqual(count,q['total_coordinates'])
        self.assertEqual(count,51936)

    def test_wrong_anchor(self):
        b=read(directory(9)/'fixed-0900.json')[0]
        self.assertEqual(anchor(12,400),(9,0))
        with self.assertRaisesRegex(ValueError,'dimensions'):
            verify_fixed((9,0),b)

    def test_source_change(self):
        for f in RELEASED:
            s=read(directory(f)/'area-source.json')
            s['curves'][0]['x'][0]+=.1
            with self.assertRaisesRegex(ValueError,'abscissa'):
                source(f,s)

    def test_bad_trajectory(self):
        row=read(directory(9)/'area-0000.json')[0]
        fixed=read(directory(9)/'fixed-0000.json')[0]
        row[7][FIELDS.index('count')]+=1
        with self.assertRaisesRegex(ValueError,'moves'):
            check_case(9,0,row,fixed)

    def test_wrong_reuse(self):
        row=read(directory(9)/'area-0000.json')[0]
        fixed=read(directory(9)/'fixed-0000.json')[0]
        row[2][0]=[1,7,800]
        with self.assertRaisesRegex(ValueError,'same factor'):
            check_case(9,0,row,fixed)

    def test_outside(self):
        row=read(directory(9)/'area-0000.json')[0]
        fixed=read(directory(9)/'fixed-0000.json')[0]
        row[6][0][0][0][0]=.5001
        with self.assertRaisesRegex(ValueError,'region'):
            check_case(9,0,row,fixed)


if __name__=='__main__':
    unittest.main(verbosity=2)
