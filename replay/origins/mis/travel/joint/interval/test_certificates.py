"""Small exact tests for the bounds and physical commands."""
from decimal import Decimal as D
from itertools import product
import unittest

import static_bound as sb
import strict_motion as mo
import two_directions as rays
import first_gain as gain
import phase_margin as pm
import relaxation
from prove import reference, geometry, report, unique


class Certificates(unittest.TestCase):
    def test_unequal_prices(self):
        proposal = dict(price=[D('.37')],user_weights=[D('.3'),D('.9')])
        b,g = sb.gram((1,1),2,proposal)
        truth = sb.T//100
        self.assertEqual(sb.sign(b,g,truth-1), -1)
        self.assertEqual(sb.sign(b,g,truth+1), 1)
        lo,hi = sb.spectral((1,1),2,proposal)
        self.assertLess(lo,truth)
        self.assertGreater(hi,truth)
        for bad in ([1,0],[1,-1],[1],[1,1,1]):
            with self.assertRaises(ValueError):
                sb.gram((1,1),2,dict(proposal,user_weights=bad))

    def test_identical_rays(self):
        m,k = (1,3),2
        z = dict(price=[1,1,1],user_weights=[1,1])
        _,_,hi,which = sb.certify(m,k,z)
        self.assertEqual((hi,which),(9*sb.T//100,'coherent'))
        for m,k in [((1,64),4),((8,8),2)]:
            # Each two-ray optimum lies strictly inside the coherent range.
            self.assertTrue(4096*sb.T//400 < sb.half_angle(m,k) < 4096*sb.T//100)

    def test_relaxed(self):
        # Normalized private coordinates contribute one in total. The
        # shared coordinate gives 0 and 2 for the two possible signs.
        one = (sb.dy.ONE,sb.dy.ZERO)
        col = (sb.dy.ZERO,sb.dy.ONE)
        rows = [(1,[(1,0)]),(1,[(0,1)])]
        for entry,truth in ((col,1),(sb.dy.conj(col),3)):
            score = relaxation.score([[one,entry]],rows)
            self.assertTrue(truth*sb.T//100-2 <= score <= truth*sb.T//100)
        proposal = dict(price=[D('.0300000001')]*3,user_weights=[D('.5')]*2)
        limit = 9*sb.T//100
        lo,hi,p = relaxation.bracket((1,3),2,proposal,0,limit)
        self.assertEqual(hi,limit)
        self.assertTrue(0 <= hi-lo <= sb.T//10**8 and p<120)
        with self.assertRaises(ValueError):
            relaxation.score([[one]],[(0,[(0,0)])])

    def test_unit_circle(self):
        for v in ((-1,0),(0,1),(0,-1),(1,0),(D('-.8'),D('.6'))):
            a = mo.unit_pair(v)
            c = sb.dy.energy(a)
            self.assertTrue(c.lo <= sb.S <= c.hi)
        for bad in ((0,0),(1,1),(D('.7'),D('.7'))):
            with self.assertRaises(ValueError):
                mo.unit_pair(bad)
        self.assertEqual(mo.angle(0),(mo.Q,0))
        self.assertEqual(mo.pairs([1,0]),mo.pairs([[1,0]]))

    def test_asymmetric_rectangle(self):
        # Direct products on a 2 by 4 including a non-square moving window.
        # Azimuths -60, 0 and 60 give exact radical direction cosines.
        m,n,k = (2,4),(2,1),3
        p = [(1,0),(0,1),(D('-.8'),D('.6')),(-1,0)]*2
        q = [(0,-1),(1,0)]
        scores = mo.table(m,n,k,mo.pairs(p),mo.pairs(q))
        root = sb.number(3).root()
        for j,(s,c) in enumerate(((-root,sb.number(1)),(sb.number(0),sb.number(2)),(root,sb.number(1)))):
            for col in range(4):
                z = (sb.dy.ZERO,sb.dy.ZERO)
                for r,t in product(range(2),range(4)):
                    v = mo.unit_pair(p[4*r+t])
                    if t==col:
                        v = sb.dy.mul(v,mo.unit_pair(q[r]))
                    h = sb.turn((r*s+t*c)/(4*sb.ROOT2))
                    z = sb.dy.add(z,sb.dy.mul(v,h))
                a = sb.dy.energy(z)/100
                est = scores[j][col]
                self.assertTrue((est-1)*sb.S <= a.lo*sb.T <= a.hi*sb.T <= (est+2)*sb.S)
        self.assertNotEqual(scores[0],scores[2])

    def test_visits(self):
        for H,W in ((2,3),(3,2),(1,5),(4,1)):
            scores = [[(i*9+j*11+j*i)%17 for j in range(H*W)] for i in range(3)]
            brute = []
            for path in product(range(H*W),repeat=3):
                xy = [(0,0)]+[divmod(j,W) for j in path]+[(0,0)]
                cost = sum(abs(a-x)+abs(b-y) for (a,b),(x,y) in zip(xy,xy[1:]))
                self.assertEqual(cost,mo.path_length(path,H,W))
                brute.append((cost,min(s[j] for j,s in zip(path,scores))))
            start = min(s[0] for s in scores)
            for limit in range(13):
                best = max(v for cost,v in brute if cost<=limit)
                self.assertEqual(mo.maximum(scores,H,W,limit,start),best)
                self.assertTrue(mo.reachable(scores,H,W,limit,best))
                self.assertFalse(mo.reachable(scores,H,W,limit,best+1))

    def test_earliest(self):
        # Two equal-length sequences reach the last station.
        scores = [[0,8,8],[0,0,9]]
        self.assertEqual(gain.cost(scores,1,3,8),4)
        self.assertIsNone(gain.cost(scores,1,3,9))
        length,count,path = gain.count_paths(scores,1,3,8)
        self.assertEqual((length,count),(4,2))
        self.assertIn(path,((1,2),(2,2)))
        for h,w in ((2,3),(3,2)):
            grid = [[(i+j*j)%5 for j in range(h*w)] for i in range(4)]
            for level in range(4):
                costs = [mo.path_length(p,h,w) for p in product(range(h*w),repeat=4)
                         if min(row[j] for row,j in zip(grid,p))>=level]
                value = gain.cost(grid,h,w,level)
                self.assertEqual(value,min(costs,default=None))
                if costs:
                    self.assertEqual(gain.count_paths(grid,h,w,level)[:2],(value,costs.count(value)))

    def test_precision(self):
        x = mo.pairs([(1,0),(0,1),(-1,0),(0,-1)])
        y = mo.pairs([(D('.6'),D('.8'))])
        for u,v in zip(pm.words(x),pm.words(y),strict=True):
            self.assertEqual(u,x)
            raw = mo.table((2,2),(1,1),4,u,v)
            for path in ([0,1,2,3],[3,1,1,0]):
                lo = pm.route_floor((2,2),(1,1),4,u,v,path)
                self.assertEqual(lo,max(0,min(row[j] for row,j in zip(raw,path))-1))
        # Amplitude margin 4-2=2, 10 terms, so pi/16 is safe.
        self.assertEqual(pm.sufficient((3,3),(1,1),16*sb.T//100,4*sb.T//100-sb.EPS),(199999999,4))
        self.assertEqual(pm.sufficient((2,2),(1,1),sb.T,sb.T),('',''))

    def test_angles(self):
        for m in ((2,1),(1,2)):
            d = pm.angular_factor(m)-sb.PI/sb.ROOT2
            self.assertTrue(d.lo <= 0 <= d.hi)
        # For this two-cell array the user order limits the radius.
        a = pm.azimuth((2,1),(1,2),32,4*sb.T//100,sb.T//100)
        self.assertTrue(33_000_000 < a < 34_000_000)
        self.assertEqual(pm.azimuth((2,1),(2,1),8,sb.T,sb.T),'')

    def test_path_reversal(self):
        for m,n,k,a,b in [((8,8),(6,6),2,4,6),((1,64),(1,36),4,1,8)]:
            left = rays.optimum(m,n,k,a,b)
            right = rays.optimum(m,n,k,b,a)
            self.assertEqual(left,right)
            x,y = rays.build(m,n,k,b,a)
            self.assertEqual(len(x),64)
            self.assertEqual(len(y),n[0]*n[1])
            H,W = m[0]-n[0]+1,m[1]-n[1]+1
            limit,route = rays.closure(a,b,H,W,k)
            l,h,q = rays.implemented(m,n,k,a,b,limit)
            self.assertEqual(q,route)
            self.assertLessEqual(max(l,left[0]),min(h,left[1]))

    def test_budget_equality(self):
        for h,w in ((3,5),(1,6)):
            for a in range(h*w):
                for b in range(a,h*w):
                    fee,order = rays.closure(a,b,h,w,2 if h>1 else 4)
                    self.assertEqual(fee,mo.path_length(order,h,w))
                    self.assertLessEqual(fee,2*(h+w-2))
        for code,k in (((1,64),4),((8,8),2)):
            count = code[0]*code[1]
            sig = tuple(sorted(rays.Counter((1,rays.axis(code,j)) for j in range(count)).items()))
            _,hi,_ = rays.envelope(k,sig)
            self.assertLessEqual(abs(sb.half_angle(code,k)-hi),1)

    def test_rejections(self):
        raw = [[6,17],[1,17]]
        for path,c,b in [([1],2,2),([1,1],1,2),([1,1],2,1),([-1,1],2,2),([2,1],2,2)]:
            with self.assertRaises(ValueError):
                mo.test_route(raw,(1,2),(1,1),path,c,b)
        with self.assertRaises(ValueError):
            unique([('duplicate',0),('duplicate',0)])
        with self.assertRaises(ValueError):
            reference(10,(8,12),(5,8),8)

    def test_comparison(self):
        self.assertEqual(len(list(geometry())),711)
        self.assertEqual(reference(10,(8,12),(6,8),8),((12,12),8))
        self.assertEqual(reference(9,(8,8),(6,6),8),((8,8),8))
        # A poor supplied route does not prove the command loses on all routes.
        rec = report((9,0),'sample','locked_1',(2,3,4*sb.T,[0],0,2,{}),
                     ('fixed',sb.T,2*sb.T))
        self.assertEqual(rec['verdict'],'open')


if __name__=='__main__':
    unittest.main()
