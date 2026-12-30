"""Integer controls for recovery from triples of square words (Section 10.16)."""
import unittest
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd, isqrt


@lru_cache(None)
def cyclotomic(n):
    """Φ_n, in increasing degree order, by exact monic division of X^n−1."""
    a = [-1]+[0]*(n-1)+[1]
    for d in range(1, n):
        if n % d:
            continue
        b = cyclotomic(d)
        quotient = [0]*(len(a)-len(b)+1)
        for i in reversed(range(len(quotient))):
            scale = a[i+len(b)-1]
            quotient[i] = scale
            for j, value in enumerate(b):
                a[i+j] -= scale*value
        if any(a):
            raise ArithmeticError("nonzero remainder")
        a = quotient
    return tuple(a)


@lru_cache(None)
def root_powers(n):
    polynomial = cyclotomic(n)
    coeff = (1,)+(0,)*(len(polynomial)-2)
    powers = []
    for _ in range(n):
        powers.append(coeff)
        coeff = tuple(x-coeff[-1]*y for x, y in zip((0,)+coeff[:-1], polynomial[:-1], strict=True))
    if coeff != powers[0] or len(set(powers)) != n:
        raise ArithmeticError("incorrect order")
    return powers


def nonzero(n, exponents):
    powers = root_powers(n)
    counts = Counter(v % n for v in exponents)
    return any(sum(c*powers[i][j] for i, c in counts.items()) for j in range(len(powers[0])))


def step(n, e, u, v):
    # e=(2,3), e'=(-1,-1) give a unimodular change of coordinates.
    return (u*e[0]-v) % n, (u*e[1]-v) % n


class PatchTriplesTests(unittest.TestCase):
    def test_repeated_roots_and_sharp_count(self):
        for n, p in [(6, 2), (15, 3), (35, 5), (45, 3), (63, 3)]:
            for length in range(1, p):
                # Remove a common phase; allow repeated terms even at zero.
                for tail in combinations_with_replacement(range(n), length-1):
                    self.assertTrue(nonzero(n, (0, *tail)))
            self.assertFalse(nonzero(n, [j*(n//p) for j in range(p)]))

    def test_whole_block_fixes_phase_on_a_line(self):
        q = 7
        blocks = {}
        for length in range(1, q+1):
            for word in product((0, 1), repeat=length):
                def block(t, row=word):
                    return tuple(row[(i+t) % len(row)] for i in range(-q, q+1))

                k = min(t for t in range(1, length+1) if word[t:]+word[:t] == word)
                same = [t for t in range(length) if block(t) == block(0)]
                self.assertEqual(same, list(range(0, length, k)))
                self.assertEqual(blocks.setdefault(block(0), (k, word[:k])), (k, word[:k]))
        # The centre alone can recur at distinct phases of a minimal cycle.
        self.assertEqual([t for t, c in enumerate((1, 0, 1, 0, 0)) if c], [0, 2])

    def test_oblique_lines_and_exact_subgroup_support(self):
        n, e = 35, (2, 3)
        for k in [1, 5, 7, 35]:
            starts = [(0, 0), (3, 6), (1, 11), (10, 25)]
            sites = {step(n, e, u+t, v) for u, v in starts for t in range(0, n, k)}
            self.assertEqual(len(sites), len(starts)*n//k)
            actual = {(x, y) for x, y in product(range(n), repeat=2)
                      if nonzero(n, (x*i+y*j for i, j in sites))}
            expected = {(x, y) for x, y in product(range(n), repeat=2)
                        if k*(x*e[0]+y*e[1]) % n == 0}
            self.assertEqual(actual, expected)
        # Exactly p lines can cancel even on the annihilator.
        sites = [step(n, e, 0, v) for v in range(0, n, 7)]
        self.assertFalse(nonzero(n, (3*i-2*j for i, j in sites)))

    def test_translation_agreement_on_intersections(self):
        # Dual first coordinates are multiples of n/k. The other is free.
        n = 105
        periods = (15, 21, 35)
        for k, l in product(periods, repeat=2):
            common = set(range(0, n, n//k)) & set(range(0, n, n//l))
            self.assertEqual(common, set(range(0, n, n//gcd(k, l))))
            for diff in range(n):
                agree = all(x*diff % n == 0 for x in common)
                self.assertEqual(agree, diff % gcd(k, l) == 0)
        solutions = {tuple(t % k for k in periods) for t in range(n)}
        for a, b, c in product(*(range(k) for k in periods)):
            compatible = (a-b) % 3 == (a-c) % 5 == (b-c) % 7 == 0
            self.assertEqual(compatible, (a, b, c) in solutions)

    def test_patch_size_and_no_prime_power_assumption(self):
        for p, n in ((2, 210), (3, 45), (5, 35), (7, 7**3*11*13),
                     (101, 101*103**3), (1000003, 1000003*1000033)):
            m = isqrt(p-1)
            length = (n+m-1)//m
            self.assertLess(((n+length-1)//length)**2, p)
            if p > 10**6:
                self.assertLess(400*length, n//2)


if __name__ == "__main__":
    unittest.main()
