"""Finite checks for the exact odd-prime-power patch radius (Section 10.19)."""
import unittest
from collections import Counter
from itertools import product


def shifted(n, sites, dx, dy):
    return {((x+dx) % n, (y+dy) % n) for x, y in sites}


def examples(p, t):
    m, n = p*t, p*p*t
    a = {(i*(m-t), j*m) for i, j in product(range(p), repeat=2)}
    b = {(k*t, m//2 + m*((k % p+k//p) % p)) for k in range(p*p)}
    return n, a, b, a | b, shifted(n, a, t, 0) | b


def point_counts(n, field):
    return Counter(((x-u) % n, (y-v) % n, (z-u) % n, (w-v) % n)
                   for (u, v), (x, y), (z, w) in product(field, repeat=3))


def words(n, field, r):
    table = {}
    for x, y in field:
        for i, j in product(range(-r, r+1), repeat=2):
            key = (x-i) % n, (y-j) % n
            table.setdefault(key, set()).add((i, j))
    return [tuple(sorted(table.get(z, ()))) for z in product(range(n), repeat=2)]


def check_word_triples(case, n, a, b, r):
    # Count actual square words, including empty words. For small examples
    # no sparsity or phase argument is needed.
    def counts(table, da, db):
        return Counter((table[i*n+j], table[((i+da[0]) % n)*n+(j+da[1]) % n],
                        table[((i+db[0]) % n)*n+(j+db[1]) % n])
                       for i, j in product(range(n), repeat=2))

    u, v = words(n, a, r), words(n, b, r)
    for da, db in product(product(range(n), repeat=2), repeat=2):
        case.assertEqual(counts(u, da, db), counts(v, da, db), (n, r, da, db))


def cyclic_distance(n, x):
    return min(x % n, -x % n)


class ExactRadiusTests(unittest.TestCase):
    def test_twisted_period_and_no_translation(self):
        for p, t in ((2, 1), (2, 2), (3, 1), (3, 3), (5, 5), (7, 1), (11, 11)):
            n, a, b, f, g = examples(p, t)
            m = p*t
            self.assertEqual(shifted(n, a, 0, m), a)
            self.assertEqual(shifted(n, b, m, m), b)
            self.assertNotEqual(shifted(n, b, 0, m), b)
            for marks in (f, g):
                self.assertEqual(len(marks), 2*p*p)
                u, v = next(iter(marks))
                for x, y in marks:
                    self.assertEqual(shifted(n, marks, x-u, y-v) == marks, (x, y) == (u, v))
                self.assertEqual(min(max(cyclic_distance(n, x-u), cyclic_distance(n, y-v))
                                     for x, y in marks for u, v in marks if (x, y) != (u, v)), m//2)
            x, y = next(iter(f))
            self.assertFalse(any(shifted(n, f, u-x, v-y) == g for u, v in g))

    def test_all_point_triples_for_separated_marks(self):
        for p, t in ((2, 1), (2, 4), (3, 1), (3, 3), (3, 9), (5, 5), (7, 1)):
            n, _, _, f, g = examples(p, t)
            self.assertEqual(point_counts(n, f), point_counts(n, g))
            r = (p*t//2-1)//2
            self.assertLess(2*r, p*t//2)
            self.assertGreaterEqual(2*(r+1), p*t//2)

    def test_literal_words_and_empty_entries(self):
        for p, t in ((2, 1), (2, 2), (3, 1)):
            n, _, _, f, g = examples(p, t)
            check_word_triples(self, n, f, g, (p*t//2-1)//2)

    def test_witness_at_first_sufficient_radius(self):
        # In the odd case a word can see a vertical pair at separation
        # floor(m/2). The following three such pairs identify the twist.
        for p, t in ((3, 1), (3, 3), (3, 9), (5, 1), (5, 5), (7, 1), (11, 11)):
            n, _, _, f, g = examples(p, t)
            m = p*t
            d, r = m//2, (m+1)//4
            self.assertLessEqual(max(d//2, d-d//2), r)
            pattern = {(x, (y+h) % n) for x, y in [(0, 0), (m-t, -m), ((p-1)*(m-t), -m)]
                       for h in (0, d)}
            self.assertEqual([sum(shifted(n, pattern, x, y) <= field for x, y in field)
                              for field in (f, g)], [1, 0])

    def test_square_difference_cover(self):
        for m in (1, 3, 5, 7, 9, 25, 27, 49, 81):
            r = (m+1)//4
            # The two Cartesian coordinates can be chosen independently.
            for j in range(r+1):
                terms = range(-j, j+1)
                self.assertEqual(len({(x-y) % m for x, y in product(terms, repeat=2)}) == m, j == r)

    def test_three_sides_keep_every_pair_displacement(self):
        # For the 2+2+1 observations one can place each pair independently.
        for m in (1, 3, 5, 7, 9, 25, 27, 49, 81):
            r = (m+1)//4
            sides = {(x, y) for x, y in product(range(-r, r+1), repeat=2)
                     if x == -r or abs(y) == r}
            self.assertEqual(len(sides), 6*r+1)
            diff = {(x-u, y-v) for (x, y), (u, v) in product(sides, repeat=2)}
            self.assertEqual(diff, set(product(range(-2*r, 2*r+1), repeat=2)))
            self.assertEqual(len({(x % m, y % m) for x, y in diff}), m*m)

    def test_self_complementary_base_before_dilation(self):
        # Simon, Corollary 3.4, applies to the base sets before dilation.
        n, _, _, f, g = examples(2, 1)
        torus = set(product(range(n), repeat=2))
        for field in (f, g):
            self.assertEqual(shifted(n, field, 2, 0), torus-field)
        for x, y in torus:
            counts = [len(field & shifted(n, field, x, y)) for field in (f, g)]
            self.assertEqual(*counts)
            if y % 2:
                self.assertEqual(counts, [4, 4])
        self.assertEqual(point_counts(n, f), point_counts(n, g))
        for t in (2, 3, 5):
            size, _, _, a, b = examples(2, t)
            for field, scaled in ((f, a), (g, b)):
                self.assertEqual({(t*x, t*y) for x, y in field}, scaled)
                self.assertLess(2*len(scaled), size*size)

    def test_ball_pair_in_the_same_coordinates(self):
        # T. J. Ball, The Impossible Twins, p. 4, DOI 10.5281/zenodo.25204215.
        # Both sets use the same change of axes; only the translations differ.
        n, _, _, f, g = examples(2, 1)
        d0, d1 = [{(2*i, (2*i*j+y) % 4) for i, y in product(range(2), repeat=2)}
                  for j in (0, 1)]
        a = shifted(n, d0, 1, 0) | shifted(n, d1, 2, 0)
        b = shifted(n, d0, 1, 0) | shifted(n, d1, 0, 3)
        self.assertEqual(f, shifted(n, {(y, x) for x, y in b}, 0, 1))
        self.assertEqual(g, shifted(n, {(y, x) for x, y in a}, 1, 1))
        offsets = list(product(range(n), repeat=2))
        for field in (a, b):
            pairs = {u: len(field & shifted(n, field, *u)) for u in offsets}
            self.assertEqual(pairs, dict.fromkeys(offsets, 4) | {(0, 0): 8, (0, 2): 0})
            triples = point_counts(n, field)
            for u, v in product(offsets, repeat=2):
                delta = ((v[0]-u[0]) % n, (v[1]-u[1]) % n)
                self.assertEqual(2*triples[u+v], pairs[u]+pairs[v]+pairs[delta]-8)

    def test_single_variable_coset_recovers_all_letters(self):
        # The word on one coset can be constant. The translated words at
        # cosets meeting the one variable letter must cover the whole torus.
        for n, p in ((9, 3), (25, 5), (27, 3), (49, 7)):
            m = n//p
            r = (m+1)//4
            square = set(product(range(-r, r+1), repeat=2))
            centres = set().union(*(shifted(n, square, i*m, j*m) for i, j in product(range(p), repeat=2)))
            self.assertEqual(len(centres), p*p*(2*r+1)**2)
            self.assertEqual(len(centres) == n*n, m == 3)
            self.assertEqual(len(set().union(*(shifted(n, square, x, y) for x, y in centres))), n*n)

    def test_hexagon_difference_cover(self):
        for m in (1, 3, 5, 7, 9, 11, 25, 27, 49):
            r = (2*m//3+1)//2
            ball = {(x, y) for x, y in product(range(-r, r+1), repeat=2) if abs(x+y) <= r}
            diffs = {((x-u) % m, (y-v) % m) for (x, y), (u, v) in product(ball, repeat=2)}
            self.assertEqual(len(diffs), m*m)


if __name__ == "__main__":
    unittest.main()
