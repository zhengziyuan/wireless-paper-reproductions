"""Deterministic arithmetic and negative tests for the independent verifier."""
from fractions import Fraction as F
from random import Random
from pathlib import Path
import unittest
from dyadic import (I, S, number, nth_root, PI, unit_turn, lobe, Column,
                    energy, ZERO, ONE)
from certify import read, command, feasible, limit
from grid import Setting


class Arithmetic(unittest.TestCase):
    def encloses(self, box, value):
        self.assertLessEqual(box.lo, value*S)
        self.assertLessEqual(value*S, box.hi)

    def test_rationals(self):
        rng = Random(480)
        for _ in range(240):
            a,b = sorted(rng.randrange(-5*S,5*S) for _ in range(2))
            c,d = sorted(rng.randrange(1,5*S) for _ in range(2))
            x,y = I(a,b),I(c,d)
            for p in (F(a,S),F(a+b,2*S),F(b,S)):
                self.encloses(x.square(),p*p)
                self.encloses(-x,-p)
                for q in (F(c,S),F(c+d,2*S),F(d,S)):
                    self.encloses(x+y,p+q)
                    self.encloses(x-y,p-q)
                    self.encloses(x*y,p*q)
                    self.encloses(x*(-y),-p*q)
                    self.encloses(x/y,p/q)
                self.encloses(x/11,p/11)
            v = y.root()
            self.assertLessEqual(v.lo*v.lo,c*S)
            self.assertGreaterEqual(v.hi*v.hi,d*S)
        with self.assertRaises(ValueError):
            _ = ONE/I(0,1)
        with self.assertRaises(ValueError):
            _ = I(-1,1).root()

    def test_turns(self):
        self.assertGreater(PI.lo*10**16,31415926535897932*S)
        self.assertLess(PI.hi*10**16,31415926535897933*S)
        self.encloses(lobe(ZERO),1)
        for n in (0,1,10**10,-10**10):
            for i,ref in enumerate(((1,0),(0,1),(-1,0),(0,-1))):
                z = unit_turn(number(4*n+i,4))
                self.encloses(z[0],ref[0])
                self.encloses(z[1],ref[1])
            for j in range(-8,9):
                z = unit_turn(number(17*n+j,17))
                self.encloses(energy(z),1)
                self.assertLess(energy(z).hi-energy(z).lo,2**30)
        self.encloses(nth_root(5**10,10),5)

    def test_inner(self):
        rng = Random(254)
        for _ in range(60):
            seq = [((rng.randint(-8,8),rng.randint(-8,8)),
                    (rng.randint(-8,8),rng.randint(-8,8))) for _ in range(7)]
            a = Column((number(r,9),number(i,13)) for (r,i),_ in seq)
            b = Column((number(r,11),number(i,7)) for _,(r,i) in seq)
            x,y = a.inner(b)
            self.encloses(x,sum(F(r*u,99)+F(i*v,91) for (r,i),(u,v) in seq))
            self.encloses(y,sum(F(r*v,63)-F(i*u,143) for (r,i),(u,v) in seq))

    def test_reject(self):
        root = Path(__file__).resolve().parent
        data = read(root/'witnesses')
        actual = data['M045']['achievable']
        for value in ((1.0,0),(1,'0'),(0,3),(1,2**54)):
            with self.assertRaises(ValueError):
                command(list(value))
        actual['beams'][0][1][0] = [2**60,0]
        with self.assertRaisesRegex(ValueError,'power or protected'):
            feasible(Setting(20,11),actual)
        price = data['M045']['upper']
        price['rho'][0] = -1
        with self.assertRaisesRegex(ValueError,'integer weights'):
            limit(Setting(20,11),price)
        price['rho'][0] = 0
        price['lambda'] = [1,1,1,1,1,0]
        with self.assertRaisesRegex(ValueError,'integer weights'):
            limit(Setting(20,11),price)


if __name__ == '__main__':
    unittest.main()
