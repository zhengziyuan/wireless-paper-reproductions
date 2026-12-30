"""Positive and negative controls for the visibility reduction."""
from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'curves'))
from visibility import HERE,load,features,checked,applicable,agreement,exchange,cases20


class GateChecks(unittest.TestCase):
    def test_activation(self):
        # Path masks must be paired before reducing, across the two directions.
        for x in range(4):
            for y in range(4):
                paths={}
                for key,mask in [('br',x),('rb',y)]:
                    paths[key]=np.array([[0.,0.,1. if mask&(1<<t) else -1.]for t in range(2)])
                r=features(paths)
                self.assertEqual(r['blocked'],not bool(x&y))
                self.assertEqual(r['bs_hidden'],x==0)
                self.assertEqual(r['ris_hidden'],y==0)

    def test_limits(self):
        case=dict(rotation_legend={'swept_array':'BS','other_fixed_half_width_deg':45},point=0)
        self.assertEqual(applicable(case,True),[1,2,3,4,5,6])
        self.assertEqual(applicable(case,False),[5,6])
        self.assertEqual(applicable({},False),[6])
        self.assertEqual(applicable({},True),[3,4,6])

    def test_all_results(self):
        plan=load(HERE.parents[3]/'coverage/isac-plan.json')
        pages=[load(HERE/f'python-{j}.json')for j in range(4)]
        native=[load(HERE/f'matlab-{j}.json')for j in range(4)]
        result=checked(plan,HERE.parent,pages,native)
        self.assertEqual(result,load(HERE/'summary.json'))
        self.assertGreater(result['minimum_margin'],1e-10)
        self.assertLess(result['terminal_error'],1e-7)
        self.assertEqual(result['new_beam_optimizations'],0)
        self.assertEqual(len(result['indices']['rho']),1)
        self.assertEqual(len(result['indices']['rotation']),55)
        for j,c in enumerate(cases20(plan)):
            x=exchange(100*j,c)
            self.assertEqual(len(x),20)
            self.assertEqual(x[0],100*j)


    def test_injected_leak(self):
        a=load(HERE/'python-0.json')
        b=load(HERE/'matlab-0.json')
        j=next(i for i,x in enumerate(a) if x['blocked'])
        b[j][-1]=1.e-14
        with self.assertRaisesRegex(ValueError,'derivative'):
            agreement(a,b)


if __name__=='__main__':
    unittest.main()
