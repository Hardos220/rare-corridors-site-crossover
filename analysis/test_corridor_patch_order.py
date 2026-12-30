"""Exact counts for the sharp number of prescribed entries in Section 10.20."""
import unittest
from itertools import combinations_with_replacement, product

from test_corridor_patch_exact import examples, shifted


def layers(p, scale=1):
    """Three disjoint residue classes on the p^3 torus, embedded by dilation."""
    n = p**3 * scale
    a = {(p*i, p*j) for i in range(p) for j in range(p*p)}
    b = {(1+p*i, p*j) for i in range(p*p) for j in range(p)}

    def marks(phase):
        c = {(p*i, 1+p*j) for i, j in product(range(p*p), repeat=2) if (i+j) % p == phase}
        return {(scale*x, scale*y) for x, y in a | b | c}

    return n, marks(0), marks(1)


def count(n, marks, pattern):
    """The origin belongs to every pattern used below."""
    assert (0, 0) in pattern
    return sum(shifted(n, pattern, x, y) <= marks for x, y in marks)


def fourth_rows(n, marks):
    """One row for each unordered pair of offsets; every final offset is counted."""
    if len(marks) >= 256:
        raise ValueError("need a wider digit for these counts")
    origins = [0] * (n*n)
    rows = []
    for k, (x, y) in enumerate(sorted(marks)):
        row = 0
        for u, v in marks:
            d = (u-x) % n * n + (v-y) % n
            origins[d] |= 1 << k
            row |= 1 << (8*d)
        rows.append(row)
    # Each digit counts at most len(marks) origins, so addition is carry-free.
    for i, j in combinations_with_replacement(range(n*n), 2):
        common = origins[i] & origins[j]
        counts = 0
        while common:
            bit = common & -common
            counts += rows[bit.bit_length()-1]
            common ^= bit
        yield counts


class PatchOrderTests(unittest.TestCase):
    def check_full_and_distinct(self, n, f, g):
        for marks in (f, g):
            x, y = min(marks)
            self.assertEqual([(u, v) for u, v in marks
                              if shifted(n, marks, u-x, v-y) == marks], [(x, y)])
        x, y = min(f)
        self.assertFalse(any(shifted(n, f, u-x, v-y) == g for u, v in g))

    def test_triangle_and_its_inverse(self):
        for p in (3, 5, 7, 11):
            f = {(0, 0), (1, 0), (0, 1)}
            g = {(-x % p, -y % p) for x, y in f}
            self.check_full_and_distinct(p, f, g)
            for z in product(range(p), repeat=2):
                self.assertEqual(count(p, f, {(0, 0), z}), count(p, g, {(0, 0), z}))
            self.assertEqual([count(p, marks, f) for marks in (f, g)], [1, 0])

    def test_four_entries_detect_twist(self):
        for p in (3, 5, 7, 11, 13):
            n, _, _, f, g = examples(p, 1)
            d = p//2
            pattern = {(0, 0), (0, d), ((p-2)*(p-1), 0), (1, d+2*p)}
            self.assertLessEqual(d, 2*((p+1)//4))
            self.assertEqual([count(n, marks, pattern) for marks in (f, g)], [1, 0])

    def test_direct_fourth_rows_against_literal_counts(self):
        n, _, _, f, _ = examples(2, 1)
        offsets = list(product(range(n), repeat=2))
        pairs = combinations_with_replacement(offsets, 2)
        for (u, v), row in zip(pairs, fourth_rows(n, f), strict=True):
            expected = [count(n, f, {(0, 0), u, v, w}) for w in offsets]
            self.assertEqual(row.to_bytes(n*n, "little"), bytes(expected))

    def test_every_four_point_count_side_27(self):
        n, f, g = layers(3)
        self.assertEqual((n, len(f), len(g)), (27, 81, 81))
        rows = 0
        for left, right in zip(fourth_rows(n, f), fourth_rows(n, g), strict=True):
            self.assertEqual(left, right)
            rows += 1
        self.assertEqual(rows, n*n*(n*n+1)//2)

    def test_five_entries_in_three_patches(self):
        for p, scale in ((3, 1), (3, 3), (5, 1), (5, 5), (7, 1)):
            n, f, g = layers(p, scale)
            self.check_full_and_distinct(n, f, g)
            d = scale*p*(p-1)
            pattern = {(0, 0), (scale, 0), (d, d), (d+scale, d), (0, scale)}
            self.assertLessEqual(scale, 2*((n//p+1)//4))
            self.assertEqual([count(n, marks, pattern) for marks in (f, g)], [1, 0])

    def test_two_slopes_cover_imprimitive_frequencies(self):
        for p in (3, 5, 7, 11, 13):
            n = p*p
            for b in range(1, p):
                for a, c in product(range(p), repeat=2):
                    if c == 0:
                        continue
                    v = c*pow(b, -1, p) % p
                    u = (p*a-v) % n
                    self.assertTrue(u % p and v % p)
                    self.assertEqual(((u+v) % n, (p*b*v) % n), (p*a, p*c))


if __name__ == "__main__":
    unittest.main()
