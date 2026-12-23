"""Direct enumeration independent of the future-area formula."""
from fractions import Fraction as F
from itertools import product
import unittest
from lock import H, L, Curve, local_gap, best, state, cutoffs


def area(log):
    # Integrate by individual death jumps, including all tied withdrawals at risk.
    p, total = F(1), F(H-L)
    for day in sorted(set(k for k,dead in log if dead and k<H)):
        d = sum(k == day and dead for k,dead in log)
        n = sum(k >= day for k,dead in log)
        change = p*F(d,n)
        p -= change
        total -= (H-max(day,L))*change
    return total


def complete(table, future):
    a, b, common, before_a, before_b = table
    left, right, shared = future
    return (area(a+left)-area(b+right)
            -area(before_a+common+shared)+area(before_b+common+shared))


class Checks(unittest.TestCase):
    def test_exhaustive(self):
        # Different denominators after removing early control deaths,
        # a tied removal, and a tail with no more people under observation.
        table = ([(850,1),(910,0)],[(960,1)],[(800,1),(900,0)],
                 [(500,1)],[(500,1),(450,1),(790,1)])
        for rem in [1,2,3]:
            day = H-rem
            options = [*product(range(day+1,H+1), (0,1)),(H+1,1)]
            for counts in [(1,1,1),(2,1,1),(1,0,2),(0,0,0),(0,2,0)]:
                a,b,common,early_a,early_b = table
                def partial(p,n):
                    return Curve(p+[(H+1,1)]*n).at(day)
                left = (partial(a,counts[0]),partial(early_a+common,counts[2]))
                right = (partial(b,counts[1]),partial(early_b+common,counts[2]))
                lo, hi = -local_gap(right,left,rem),local_gap(left,right,rem)
                values = [complete(table,tuple(map(list,log))) for log in
                          product(*(list(product(options,repeat=n)) for n in counts))]
                self.assertEqual((lo,hi),(min(values),max(values)))
                self.assertGreaterEqual(local_gap(left,right,rem,shared=False),hi)

    def test_exact_tie(self):
        # The runner-up can tie but cannot win on the final day.
        a = Curve([(H+10,0)])
        b = Curve([(H+20,1)])
        c = Curve([(H+1,1)])
        choices = {'alpha':[(a,c)],'beta':[(b,c)]}
        self.assertEqual(best(state(choices,H-1),H-1),(0,False,'alpha'))
        self.assertEqual(cutoffs(choices,(0,))[0]['day'],H-1)
        choices = {'alpha':[(Curve([(H-1,1)]),c)],'beta':[(b,c)]}
        last = cutoffs(choices,(0,))[0]
        self.assertEqual((last['day'],last['pick']),(H-1,'beta'))

    def test_no_future_peek(self):
        c = Curve([(850,1),(1100,0)])
        early = Curve([(810,1),(901,1)])
        late = Curve([(810,1),(1300,0)])
        self.assertEqual(early.at(900),late.at(900))
        self.assertNotEqual(early.at(901),late.at(901))
        self.assertEqual(local_gap((early.at(900),c.at(900)),(late.at(900),c.at(900)),195),97)

    def test_positive_regret_tie(self):
        # A, B and C span [-1,0], [0,2] and [1,1] relative to control.
        # B can tie A, but its worst regret is incurred against C.
        common = (F(100), F(0), 0)
        def band(lo,hi):
            p = F(hi-lo,3)
            return [((100+lo-p,p,1),common)]
        st = {'A':band(-1,0),'B':band(0,2),'C':band(1,1)}
        self.assertEqual(best(st,H-4),(1,False,'B'))

    def test_daily_scan(self):
        choices = {'a':[(Curve([(770,1),(820,1),(910,0)]),Curve([(883,1),(999,1)]))],
                   'b':[(Curve([(780,1),(905,0),(970,1)]),Curve([(999,1)]))],
                   'c':[(Curve([(850,1),(1080,1),(1100,1)]),Curve([(883,1),(999,1)]))]}
        # The control starting at a different age must have exactly
        # the same follow-up set after L, so remove a pre-L event only.
        for g in ['a','c']:
            choices[g][0] = choices[g][0][0],Curve([(615,1),(999,1)])
        seq = [best(state(choices,t),t) for t in range(L,H+1)]
        self.assertTrue(all(x[0]>=y[0] for x,y in zip(seq,seq[1:])))
        for row in cutoffs(choices):
            eligible = [i for i,(gap,tie,winner) in enumerate(seq)
                        if gap<=row['budget'] and (row['budget'] or not tie)]
            self.assertEqual(L+min(eligible),row['day'])


if __name__=='__main__':
    unittest.main()
