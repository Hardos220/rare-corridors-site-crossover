"""Integer checks of the two examples in Section 10.17, including all patch triples."""
import unittest
from collections import Counter
from itertools import product
from math import isqrt

import numpy as np


def translate(n, sites, a, b):
    return {((x+a) % n, (y+b) % n) for x, y in sites}


def coarse(p, q, scale):
    n = p*q
    if p < 5:
        reps = range(q)
        heights = [int(i == 0) for i in range(q)]
    else:
        assert p == q
        order = [*range(0, p, 2), *range(p-2, 0, -2)]
        reps = [p*i+j for i, j in enumerate(order)]
        heights = [1, 0, *range(2, p)]
    a = set(product(reps, range(0, n, q)))
    b = {(x, max(1, (p-1)//2)+q*heights[x % q]) for x in range(n)}
    return tuple({(scale*x, scale*y) for x, y in translate(n, a, t, 0) | b} for t in (0, 1))


def spacing(p, m, b):
    if b == 4:
        return m-4
    return m-1 if (m-1) % p else m-2


def strips(p, m, b):
    n = p*m
    d = spacing(p, m, b)
    u = {(0, y) for y in range(n)}
    v = {(m//3+j*m, y) for j in range(p) for y in range(0, n, b)}
    w = {(2*m//3+j*m, (j*m+i*d) % n) for i, j in product(range(p), repeat=2)}
    return u, v, w


def parameters(n):
    p = next(k for k in range(2, isqrt(n)+1) if n % k == 0)
    m = n//p
    q = 4 if p == 2 else p
    if m % q:
        q = None
    return p, m, q, p if m % p else 4


def patch_table(n, sites, r):
    """Column a gives the exact binary word at x+a for each possible origin x."""
    field = np.zeros((n, n), dtype=np.int32)
    for x, y in sites:
        field[x, y] = 1
    words = np.zeros_like(field)
    for dx, dy in product(range(-r, r+1), repeat=2):
        words = 2*words+np.roll(field, (dx, dy), axis=(0, 1))
    return np.stack([np.roll(words, a, axis=(0, 1)).ravel()
                     for a in product(range(n), repeat=2)])


def counts_for_first_shift(table, a):
    # Nine bits per letter. Rows correspond to all second shifts. Sorting
    # the packed triples retains each multiplicity including the empty word.
    first = (table[0] << 18) | (table[a] << 9)
    return np.sort(table | first, axis=1)


class PatchObstructionTests(unittest.TestCase):
    def check_arrays(self, n, left, right, r):
        self.assertEqual(len(left), len(right))
        for a, b in product(range(n), repeat=2):
            f = translate(n, left, a, b)
            self.assertNotEqual(f, right)
            self.assertEqual(f == left, (a, b) == (0, 0))
            self.assertEqual(translate(n, right, a, b) == right, (a, b) == (0, 0))
        if not 0 <= r <= 1:
            raise ValueError("the direct packing allows at most nine bits per word")
        x, y = (patch_table(n, sites, r) for sites in (left, right))
        for a in range(n*n):
            self.assertTrue(np.array_equal(counts_for_first_shift(x, a),
                                           counts_for_first_shift(y, a)), (n, r, a))

    def test_coarse_arrays(self):
        for p, q, scale in ((2, 3, 1), (2, 4, 1), (3, 3, 1), (2, 3, 3)):
            self.check_arrays(p*q*scale, *coarse(p, q, scale), (scale-1)//2)

    def test_three_strips(self):
        for p, m, b, r in ((2, 3, 2, 0), (2, 5, 2, 0), (2, 6, 4, 0), (2, 9, 2, 1),
                           (2, 10, 4, 1), (3, 5, 3, 0), (3, 7, 3, 0)):
            n = p*m
            u, v, w = strips(p, m, b)
            self.check_arrays(n, u | v | w, u | v | translate(n, w, m, 0), r)

    def test_residue_counts_and_periods(self):
        for p, m, b in ((2, 6, 4), (2, 10, 4), (2, 13, 2), (3, 11, 3), (5, 13, 5), (7, 17, 7)):
            n = p*m
            u, v, w = strips(p, m, b)
            shifted = translate(n, w, m, 0)
            self.assertEqual(shifted, translate(n, w, 0, -m))
            self.assertEqual(translate(n, u, 0, -m), u)
            self.assertEqual(translate(n, v, m, 0), v)
            self.assertEqual(translate(n, v, 0, b), v)
            self.assertNotEqual(translate(n, v, 0, -m), v)
            self.assertEqual(Counter((x, y % b) for x, y in w),
                             Counter((x, y % b) for x, y in shifted))
            col = {y for x, y in w if x == 2*m//3}
            self.assertEqual([k for k in range(n) if {(y+k) % n for y in col} == col], [0])

    def test_complete_case_split(self):
        for n in range(6, 5001):
            if all(n % k for k in range(2, isqrt(n)+1)):
                continue
            p, m, q, b = parameters(n)
            r = (m-1)//8
            if q:
                self.assertEqual(m % q, 0)
                self.assertLess(2*r, max(1, (p-1)//2)*(m//q))
            else:
                self.assertTrue(n % b == 0 and m % b != 0 and n//b > p)
                self.assertLess(2*r, m//3)
                d = spacing(p, m, b)
                self.assertTrue(m//3 <= d < m)
                self.assertEqual(Counter(i*d % b for i in range(p)),
                                 Counter((i*d-m) % b for i in range(p)))

    def test_spread_representatives(self):
        # Distinct nonzero offsets have multiplicity zero unless they are
        # supported by a triple of marked sites. Count these triples directly.
        for p in (5, 7, 11):
            n = p*p
            left, right = coarse(p, p, 1)
            for points in (left, right):
                self.assertEqual(len(points), 2*n)
                for dx, dy in product(range(1-p//2, p//2), repeat=2):
                    if dx or dy:
                        self.assertTrue(points.isdisjoint(translate(n, points, dx, dy)))
                x, y = next(iter(points))
                for u, v in points:
                    self.assertEqual(translate(n, points, u-x, v-y) == points, (u, v) == (x, y))
            a, b = next(iter(left))
            self.assertFalse(any(translate(n, left, x-a, y-b) == right for x, y in right))
            if p <= 7:
                def counts(points, size=n):
                    return Counter(((x-u) % size, (y-v) % size, (z-u) % size, (t-v) % size)
                                   for (u, v), (x, y), (z, t) in product(points, repeat=3))

                self.assertEqual(counts(left), counts(right))

    def test_relations_in_a_nonfree_quotient(self):
        # D = Z/9 x Z/3. Two independent reductions can still yield
        # generators whose cyclic subgroups intersect nontrivially.
        order = 9
        xi, eta, zeta = (1, 0), (1, 1), (2, 1)

        def add(a, b):
            return tuple((a*i+b*j) % m for i, j, m in zip(xi, eta, (9, 3), strict=True))

        relations = [(a, b) for a, b in product(range(order), repeat=2) if add(a, b) == (0, 0)]
        self.assertEqual(set(relations), {(0, 0), (3, 6), (6, 3)})
        for a, b in relations:
            self.assertEqual(add(a+1, b+1), zeta)
            self.assertTrue((a+1) % 3 and (b+1) % 3)
        allowed = {(i, j) for i, j in product(range(order), repeat=2)
                   if all((a*i+b*j) % order == 0 for a, b in relations)}
        self.assertEqual(allowed, {(x, (x+3*y) % order) for x, y in product(range(9), range(3))})

    def test_p_torsion_covers_all_stabilizer_quotients(self):
        n, p = 9, 3
        torus = set(product(range(n), repeat=2))
        for u, v in ((0, 0), (0, 3), (3, 6), (1, 2), (0, 1)):
            stabilizer = {(i*u % n, i*v % n) for i in range(n)}
            preimage = {(x, y) for x, y in torus if (p*x % n, p*y % n) in stabilizer}
            self.assertEqual(set().union(*(translate(n, preimage, x, y)
                                           for x, y in product(range(-1, 2), repeat=2))), torus)


if __name__ == "__main__":
    unittest.main()
