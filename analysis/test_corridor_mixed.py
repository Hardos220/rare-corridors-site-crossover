"""Exact geometry checks for simultaneous observation in Section 10.12."""
import unittest
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import ceil

from test_corridor_triples import column_runs, placements, run_winds, turn_word


class MixedLanes:
    """Integer intervals for the slopes of Sections 10.12 and 10.13."""

    def __init__(self, n, m, w, slope=4):
        d, r = divmod(n, m)
        self.n, self.m, self.w = n, m, w
        self.rise = 1-slope*m
        self.g = -r, d+slope*r
        self.clearance = (slope+2)*w
        self.half = (n+8*m-1)//(8*m)

    def band(self, x, j):
        n, m, w = self.n, self.m, self.w
        y = self.rise*x+j*n
        if (x+j*n) % m < w:
            return -(-y//m), -(-(y+n)//m)-self.clearance
        return -(-y//m), -(-(2*y+n)//(2*m))

    def background(self, x, y):
        """The residue of m z fixes both the layer and the column modulo m."""
        t = (self.m*y-self.rise*x) % self.n
        return 2*t < self.n or (-t) % self.m < self.w and t < self.n-self.m*self.clearance


def markers(lanes, columns):
    """Use only cyclic runs and two specified sites in the neighbouring lane."""
    n, m = lanes.n, lanes.m

    def retained(x, y):
        return any((y-a) % n < b-a for a, b in columns[x % n].values())

    for x, col in enumerate(columns):
        for lo, hi in col.values():
            if 4*m*(hi-lo) <= 5*n:
                continue
            if retained(x, lo-1):
                raise AssertionError("runs were not maximal")
            y = lo-11*n//(4*m)
            if not retained(x, y) and retained(x-1, y):
                yield x, lo % n


class MixedTests(unittest.TestCase):
    def test_strips_fingers_translations_and_separation(self):
        for n in (1009, 1060, 1099):
            a = MixedLanes(n, 20, 2)
            dx, dy = a.g
            for x, j in product(range(-3, n), range(-1, 3)):
                lo, hi = a.band(x, j)
                self.assertEqual(a.band(x+n, j+4*a.m-1), (lo, hi))
                self.assertEqual(a.band(x, j+a.m), (lo+n, hi+n))
                self.assertEqual(a.band(x+dx, j+1), (lo+dy, hi+dy))
                self.assertEqual(a.band(x+a.m, j), (lo+a.rise, hi+a.rise))
                self.assertLessEqual(hi+a.w, min(a.band(x+t, j+1)[0] for t in (-1, 0, 1)))
                self.assertTrue(a.background(x, lo) and a.background(x, hi-1))
                self.assertFalse(a.background(x, lo-1) or a.background(x, hi))
                self.assertEqual(hi-lo > 2*n//(3*a.m), (x+j*n) % a.m < a.w)

    def test_cut_table_markers_and_period(self):
        for n in (1009, 1060, 1099):
            lanes = MixedLanes(n, 20, 2)
            patterns = []
            for mid in (3, 7):
                for a, b in product(range(3), repeat=2):
                    table = [[2], [b, 2], [a]] if mid == 3 else [[b], [a, 2], [2]]
                    self.assertEqual(turn_word(lanes, mid, a, b), table)
                cols = list(column_runs(lanes, mid, 0, 2))
                triple = list(markers(lanes, cols))
                expected = [(x, y % n) for x, y, _ in placements(lanes, mid)]
                self.assertEqual(triple, expected)
                self.assertLess(2*triple[-1][0], n)
                patterns.append(triple)

            def pairs(sites, n=n):
                return Counter(((x-u) % n, (y-v) % n) for (x, y), (u, v) in permutations(sites, 2))

            self.assertEqual(pairs(patterns[0]), pairs(patterns[1]))
            self.assertNotEqual(patterns[0], patterns[1])
            # Only the first marker can start a positive triple of span < N/2.
            for i, j in product(range(2), repeat=2):
                self.assertEqual(sum(all(((x+u) % n, (y+v) % n) in patterns[j] for u, v in patterns[i])
                                     for x, y in patterns[j]), int(i == j))

    def test_lifted_components_including_fingers(self):
        lanes = MixedLanes(1009, 20, 2)
        for mid, k in product((3, 7), (0, 1, 2)):
            a, b = (k, 2) if mid == 3 else (2, k)
            cols = list(column_runs(lanes, mid, a, b))
            self.assertEqual(run_winds(lanes, cols, max(k, 1)), k == 0)
            self.assertTrue(run_winds(lanes, cols, k+1))

    def test_two_slopes_and_diagonal_cost(self):
        # e1,e2,e1-e2 in the centre basis, multiplied by three.
        steps = [(2, -1), (1, 1), (1, -2)]
        for m in (20, 101, 809):
            a = Q(4*m-1, m)
            tx, ty = 2-a/(1+a), 2-1/(1+a)
            self.assertEqual(tx+ty, 3)
            self.assertEqual(2+Q(1, 2)*(tx+ty), Q(7, 2))
            for x, y in steps:
                self.assertLessEqual(abs(tx*x+ty*y), 3)
            for x, y in ((1, 0), (0, 1), (1, -1)):
                self.assertLessEqual(abs(2*x+2*y), 2)

        def triangular(x, y):
            return max(abs(x-y), abs(x+2*y), abs(2*x+y))

        self.assertEqual(min(triangular(1+5*x, 1+5*y)
                             for x, y in product(range(-2, 3), repeat=2) if x or y), 7)
        # Diagonal detours in both fields, counted on the whole period.
        lanes = MixedLanes(10009, 100, 3)
        n, m, w = lanes.n, lanes.m, lanes.w
        for start in (0, 21, -401):
            count = sum(lanes.background(i, i+start) for i in range(n))
            # Here gcd(5m-1,N)=1: the diagonal visits all residues.
            self.assertEqual(count, sum(2*z < n or (-z) % m < w and z < n-6*m*w for z in range(n)))
            self.assertLessEqual(abs(2*count-n), 2*w*(n//m+1)+1)

    def test_vertical_trial_uses_only_logarithmic_forced_sections(self):
        lanes = MixedLanes(500009, 80, 3)
        n, m, w = lanes.n, lanes.m, lanes.w
        for j in range(-m, m):
            x = n//8
            x += (-x-j*n) % m
            self.assertLess(x, n//8+m)
            for t in range(w):
                lo, hi = lanes.band(x+t, j)
                following = lanes.band(x+t, j+1)[0]
                self.assertEqual(following-hi, 6*w)
                self.assertGreater(hi-lo, 3*n//(4*m))
            # The traversing rectangle stays within the joined cores.
            for h in (-1, 1):
                for v in (Q(1, 10), Q(7, 5)):
                    z = v-Q(h*lanes.rise, 128*m)
                    self.assertTrue(0 < z < Q(3, 2))
                    self.assertTrue(z < Q(1, 5) or z > Q(13, 10))

    def test_off_diagonal_positions_and_alternative_lifts(self):
        u, v, rho = Q(5, 29), Q(27, 116), Q(21, 29)
        self.assertEqual({3*u/2+2*v, 7*(1-u)/8, 1-v-u/4}, {rho})
        self.assertGreater(rho, Q(7, 10))
        for slope in (31, 62, 127, 503):
            c = slope-Q(1, 101)
            x = (ceil(slope*u)-v)/slope
            self.assertLessEqual(abs(x-u), Q(1, slope))
            self.assertEqual((-slope*x) % 1, v)
            self.assertTrue(Q(1, 8) < x < Q(1, 4))
            forms = [(2, 2, 1/(c+1)), (2, 0, 1/(2*c-1)), (1/(c-1), -2+1/(c-1), 1/(c-1))]
            for (dx, dy), (a, b, lam) in zip([(2*x, 2*v), (1-x, -v), (x, v-1)], forms, strict=True):
                mean = (a-c*lam/2)*dx+(b-lam/2)*dy
                self.assertLessEqual(abs(mean-2*rho), Q(4, slope))
            for i, j in product(range(-2, 3), repeat=2):
                if (i, j) in {(0, 0), (-1, 0), (0, -1)}:
                    continue
                a, b = x+i, v+j
                self.assertGreater(max(abs(a-b), abs(a+2*b), abs(2*a+b)), 2*rho)

    def test_off_diagonal_markers_and_winding(self):
        # Test the actual lifted components, including every vertical extension.
        n, m, slope = 3971, 20, 31
        lanes = MixedLanes(n, m, 2, slope=slope)
        x = (ceil(slope*Q(5, 29))-Q(27, 116))/slope
        turns = (x*n)//m
        patterns = []
        for mid in (3, 7):
            triple = [(i, j % n) for i, j, _ in placements(lanes, mid, turns=turns)]
            self.assertTrue(n//8+lanes.half < triple[1][0] < triple[2][0] < n//2)
            expected = [[2], [2, 2], [0]] if mid == 3 else [[2], [0, 2], [2]]
            self.assertEqual(turn_word(lanes, mid, 0, 2, turns=turns), expected)
            cols = list(column_runs(lanes, mid, 0, 2, turns=turns))
            self.assertEqual(list(markers(lanes, cols)), triple)
            self.assertEqual(run_winds(lanes, cols, 1), mid == 3)
            patterns.append(triple)
        self.assertNotEqual(*patterns)
        self.assertEqual(*[Counter(((x-i) % n, (y-j) % n) for (x, y), (i, j) in permutations(t, 2))
                           for t in patterns])


if __name__ == "__main__":
    unittest.main()
