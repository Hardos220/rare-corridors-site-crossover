"""Exact finite checks for the sparse-word lemma and Theorem 16."""
import unittest
from collections import Counter
from itertools import combinations, product
from math import gcd

from test_corridor_patch_triples import nonzero


def dot(t, x):
    return t[0]*x[0]+t[1]*x[1]


def prime_sum(n, r, exponents):
    """Nonvanishing by grouping identical roots into r-cycles."""
    counts = Counter(i % n for i in exponents)
    return any(counts[i] != counts[(i+n//r) % n] for i in counts)


def rank(p, rows):
    pivots = {}
    for row in rows:
        a = [x % p for x in row]
        for i in range(len(row)):
            if not a[i]:
                continue
            if i not in pivots:
                k = pow(a[i], -1, p)
                pivots[i] = [x*k % p for x in a]
                break
            a = [(x-a[i]*y) % p for x, y in zip(a, pivots[i], strict=True)]
    return len(pivots)


def slope_rows(r, a, b, c):
    """Relations between three slopes imposed by supported sums at w1+w2=w3."""
    return {(x, y, -(x+y) % r) for (x, i), (y, j) in product(a, b)
            if ((x+y) % r, (i+j) % r) in c}


class PatchRadiusTests(unittest.TestCase):
    def test_units_and_primary_projections(self):
        for n in (3, 9, 15, 35, 45, 105, 315):
            units = {a for a in range(n) if gcd(a, n) == 1}
            self.assertEqual({(x+y) % n for x, y in product(units, repeat=2)}, set(range(n)))
            for k in range(2, n):
                if n % k or gcd(k, n//k) > 1:
                    continue
                e = (n//k)*pow(n//k, -1, k) % n
                self.assertEqual((e % k, e % (n//k)), (1, 0))
                self.assertEqual({(u % k, u % (n//k)) for u in units},
                                 set(product({u % k for u in units}, {u % (n//k) for u in units})))

    def test_heavy_lines_and_lifts(self):
        # Two transverse lines in one J-coset. At the intersection use
        # different outside coordinates, giving multiplicity two on P.
        r, n = 11, 121
        e = [(1+r*i, 2) for i in range(r)]+[(1, 2+r*j) for j in range(r)]
        self.assertLess(4*len(e), r*r)
        for t in product(range(n), repeat=2):
            present = prime_sum(n, r, (dot(t, x) for x in e))
            self.assertEqual(present, t[0] % r == 0 or t[1] % r == 0)
        for t in ((1, 3), (0, 7), (11, 22), (4, 11)):
            powers = [dot(t, x) for x in e]
            self.assertEqual(prime_sum(n, r, powers), nonzero(n, powers))

    def test_single_direction_and_a_mixed_frequency(self):
        # The w=0 projection is constant along H; at nonzero w one
        # changed outside coordinate makes the transverse modes visible.
        n, r, q = 25, 5, 7
        points = [(1+r*i, 2, int(i == 0)) for i in range(r)]
        self.assertLess(4*len(points), r*r)
        for w in (0, 1):
            actual = {t for t in product(range(n), repeat=2)
                      if nonzero(n*q, (q*dot(t, x)+n*w*x[2] for x in points))}
            expected = {t for t in product(range(n), repeat=2) if w or t[0] % r == 0}
            self.assertEqual(actual, expected)

    def test_two_outside_primes(self):
        # The two configurations on a fibre have the same marginal sums
        # in both outside factors. Their mixed transforms differ.
        r, q, s = 11, 13, 17
        self.assertLess(4*2*r, r*r)
        for a, b in ((0, 0), (0, 1), (1, 0), (1, 1)):
            # Coefficients along H are the first sum everywhere except
            # at zero, where the two off-diagonal points replace it.
            diagonal = [0, a*s+b*q]
            off_diagonal = [a*s, b*q]
            difference = [2*x for x in off_diagonal]+[q*s+2*x for x in diagonal]
            self.assertEqual(nonzero(2*q*s, difference), bool(a*b))

    def test_slope_agreement_even_without_zero_modes(self):
        r = 5
        base = {(0, i) for i in range(r)}
        lines = [{(x, a*x % r) for x in range(1, r)} for a in range(r)]
        narrow = [base | line for line in lines]
        rich = [set.union(*subset) for subset in combinations(lines, 4)]
        for a, b, c in product(narrow+rich, narrow+rich, [base, *rich]):
            equations = list(slope_rows(r, a, b, c))
            self.assertEqual(rank(r, equations), rank(r, [*equations, (1, -1, 0)]))

    def test_three_missing_lines(self):
        for r in (5, 7, 11, 13, 17, 19):
            for size in range(1, (r-1)//4+1):
                for occ in combinations(range(r), size):
                    self.assertTrue(any(all((i+j) % r not in occ for j in range(3))
                                        for i in range(r)))

    def test_patch_size_and_line_budget(self):
        for p in (3, 5, 7, 11, 19, 101, 1009, 1000003):
            m = (p-1)//2
            for n in (p*p, p*(p+2), p**4, p**2*(p+4)**2):
                length = (n+m-1)//m
                cells = ((n+length-1)//length)**2
                self.assertLess(4*cells, p*p)
                self.assertLess(2*cells*length, p*n)
                self.assertGreaterEqual(2*(n//(2*p))+1, n//p)
                if p > 1000:
                    self.assertLess(100*length, n//2)


if __name__ == "__main__":
    unittest.main()
