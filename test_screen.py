"""Small exact checks independent of the ITP input files."""
import unittest
from fractions import Fraction as F
from itertools import product
from screen import bounds, change_coeff, histogram, km, logrank, score
from collections import defaultdict


class Checks(unittest.TestCase):
    def test_km_boundaries_tie_and_tail(self):
        # A death on day 730 loses the entire window, a death on 1095 loses none.
        self.assertEqual(km(histogram([(730,1),(1095,1)]),1095), (182.5,0.,False))
        self.assertEqual(km(histogram([(730,1),(730,0)]),1095), (182.5,.5,True))
        self.assertEqual(km(histogram([(700,1),(720,1)]),1095), (0.,0.,False))
        self.assertEqual(km(histogram([(740,0),(950,0)]),900), (170.,1.,False))

    def test_logrank_tied_events(self):
        a = histogram([(1,1),(1,0),(3,1)])
        b = histogram([(1,1),(1,1)])
        u,v = logrank(a,b,1)
        # Hypergeometric draw of 3 deaths from 5, 3 treated.
        self.assertAlmostEqual(u, .8)
        self.assertAlmostEqual(v, .36)
        self.assertEqual(logrank(a,b,0),(0.,0.))
        self.assertEqual(logrank(b,a,3),(-u,v))
        self.assertEqual(score([(0,0),(0,0)]),0.)

    def test_tail_area_without_censoring(self):
        cases = [729,730,731,810,900,1094,1095,1096]
        for t in product(cases,repeat=4):
            expected = sum(min(365,max(0,d-730)) for d in t)/4
            measured, _, extension = km(histogram((d,1) for d in t),1095)
            self.assertFalse(extension)
            self.assertAlmostEqual(measured, expected, places=10)

    def test_all_tiny_ties_and_censors(self):
        # A second formula subtracts loss of future area at each death.
        for r in product(product([1,2,3],[0,1]), repeat=4):
            p, area = F(1), F(2)
            for day in (1,2,3):
                risk = sum(d>=day for d, _ in r)
                deaths = sum(d==day and v for d,v in r)
                if risk:
                    jump = p*F(deaths,risk)
                    area -= jump*(3-day)
                    p -= jump
            x, y, _ = km(histogram(r),3,left=1)
            self.assertAlmostEqual(x,float(area))
            self.assertAlmostEqual(y,float(p))

    def test_joint_bounds(self):
        raw = {0:(720,0),1:(830,0),2:(888,0),3:(990,1),4:(1100,0)}
        coeff = defaultdict(float)
        change_coeff(coeff,([0,3],[1,2,4]),1)
        change_coeff(coeff,([3],[1,2]),-1)
        vals = []
        for days in product([0,365],[100,365],[158,365],[260],[365]):
            vals.append(sum(days[i]*w for i,w in coeff.items()))
        a,b = bounds(coeff, raw)
        self.assertAlmostEqual(a,min(vals))
        self.assertAlmostEqual(b,max(vals))
        change_coeff(coeff,([3],[1,2]),1)
        change_coeff(coeff,([0,3],[1,2,4]),-1)
        self.assertEqual(bounds(coeff,raw),(0.,0.))


if __name__ == '__main__':
    unittest.main()
