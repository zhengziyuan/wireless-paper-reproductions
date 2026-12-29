"""Native controls, independent inputs and sensitivity data."""
from copy import deepcopy
import json
import unittest
from native_summary import (HERE, reproduce, read, load_native, validate, distance, ORDER)
from native_verify import inspect
from chapter_summary import supplement


class NativeBank(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=load_native()
        cls.extras=read(HERE/'native-sensitivity.json')
        cls.case=read(HERE/'native-case.json')
        cls.example=read(HERE/'native-example.json')

    def test_statistics(self):
        out=json.loads(json.dumps(reproduce(),allow_nan=False))
        self.assertEqual(out,read(HERE/'native-comparison.json'))
        self.assertEqual(len(self.rows),1000)
        self.assertEqual(set(out['streams']),set(ORDER))
        self.assertEqual(out['primary']['executed'],1000)
        self.assertEqual(len(self.extras),len(out['primary']['nonpasses']))

    def test_twister(self):
        from archive import state_digest
        states=read(HERE/'twister.json')
        self.assertEqual(states[0]['index'],0)
        self.assertEqual(states[0]['state'],self.example['before'])
        self.assertEqual(states[-1]['index'],1000)
        for p,q in zip(states[:-1],states[1:],strict=True):
            self.assertTrue(0<q['index']-p['index']<=40)
            self.assertEqual(len(q['state']),625)
            self.assertEqual(state_digest(q['state']),self.rows[q['index']-1]['rng']['after'])

    def test_control(self):
        r=inspect(deepcopy(self.example))
        for k in ('flags','checks','observations','stops','phase','traces','cpu','rng'):
            self.assertEqual(r[k],self.rows[0][k])
        self.assertLess(r['verified']['signal_error'],1.e-8)
        self.assertLess(r['verified']['derivative_error'],1.e-10)

    def test_rng_handoff(self):
        rows=deepcopy(self.rows[:2])
        rows[1]['rng']['before']=rows[1]['rng']['after']
        with self.assertRaises(ValueError):
            validate(rows,self.case)

    def test_signal(self):
        row=deepcopy(self.example)
        row['TwoStage']['w']['real'][0][0]+=1
        with self.assertRaises(ValueError):
            inspect(row)

    def test_beam_certificate(self):
        row=deepcopy(self.example)
        row['AO']['active'][0][0]=2e-7
        with self.assertRaises(ValueError):
            inspect(row)

    def test_lift_certificate(self):
        row=deepcopy(self.example)
        row['AO']['phase'][0][0]=2e-7
        with self.assertRaises(ValueError):
            inspect(row)

    def test_sensitivity(self):
        i=next(iter(self.extras))
        r=deepcopy(self.extras[i])
        r['prefix_error']=1
        with self.assertRaises(ValueError):
            supplement(r,self.rows[int(i)])

    def test_ties(self):
        self.assertEqual(distance([0,0,1,1],[0,1,1,1])['ecdf_gap'],.25)


if __name__=='__main__':
    unittest.main()
