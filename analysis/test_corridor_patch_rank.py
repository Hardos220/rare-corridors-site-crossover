"""Finite checks of the unrestricted set constructions of Section 10.21."""
import unittest
from collections import Counter
from itertools import product
from math import prod

from test_corridor_patch_exact import examples, point_counts
from test_corridor_patch_order import count, fourth_rows, layers


def grid(sides):
    return product(*(range(n) for n in sides))


def add(x, y, sides):
    return tuple((a+b) % n for a, b, n in zip(x, y, sides, strict=True))


def axis(r, i, length):
    return tuple(length if k == i else 0 for k in range(r))


def modulo_counts(sites, i, modulus):
    return Counter(x[:i]+(x[i] % modulus,)+x[i+1:] for x in sites)


def term_count(p, z, u, v):
    rest = [(p*b-v*a) % (p*p) for a, b in zip(z, u, strict=True)]
    return 1+sum(1 if x % p else 2 for x in rest if x)


def parts(p, h, tags):
    """Return the r axis parts and the two possible diagonals, as actual sets."""
    r = len(h)
    assert len(tags) == len(set(tags)) == r+1
    cells = [set() for _ in range(r+2)]
    sides = tuple(p*p*d for d in h)
    for x in grid(sides):
        residue = tuple(u % d for u, d in zip(x, h, strict=True))
        z = tuple(u//d for u, d in zip(x, h, strict=True))
        if residue == tags[0]:
            if sum(z) % p < 2:
                cells[r+sum(z) % p].add(x)
        elif residue in tags:
            i = tags.index(residue)-1
            if z[i] < p:
                cells[i].add(x)
    return sides, cells


def translates(sides, x, y):
    """Enumerate candidate shifts using a single mark, including for unequal sides."""
    origin = min(x)
    for destination in y:
        t = add(destination, tuple(-a for a in origin), sides)
        if all(add(v, t, sides) in y for v in x):
            yield t


class RankTests(unittest.TestCase):
    def test_order_two_exception(self):
        sides = (2, 2)
        # Up to relabelling there are at most four colours on four sites.
        seen = {}
        for value in product(range(4), repeat=4):
            f = dict(zip(grid(sides), value, strict=True))
            pairs = Counter((u, f[x], f[add(x, u, sides)]) for u in f for x in f)
            canonical = min(tuple(f[add(x, u, sides)] for x in f) for u in f)
            self.assertEqual(seen.setdefault(frozenset(pairs.items()), canonical), canonical)
            if set(value) <= {0, 1}:
                fixed = [t for t in f if all(f[x] == f[add(x, t, sides)] for x in f)]
                self.assertEqual(len(fixed) == 1, sum(value) in (1, 3))

    def test_orders_four_and_five_on_dyadic_squares(self):
        n, _, _, f, g = examples(2, 1)
        self.assertEqual(point_counts(n, f), point_counts(n, g))
        self.assertNotEqual(list(fourth_rows(n, f)), list(fourth_rows(n, g)))
        self.assertEqual(list(translates((n, n), f, g)), [])
        n, f, g = layers(2)
        _, cells = parts(2, (2, 2), [(0, 1), (0, 0), (1, 0)])
        self.assertEqual([cells[0] | cells[1] | c for c in cells[2:]], [f, g])
        self.assertEqual((n, len(f), len(g)), (8, 24, 24))
        self.assertEqual(list(fourth_rows(n, f)), list(fourth_rows(n, g)))
        witness = {(0, 0), (1, 0), (2, 2), (3, 2), (0, 1)}
        self.assertEqual([count(n, marks, witness) for marks in (f, g)], [1, 0])

    def test_distinct_tags_and_single_axis_sums(self):
        for p, h in ((2, (4, 1)), (3, (3, 1)), (2, (1, 2, 2)), (2, (2, 2, 2))):
            r = len(h)
            tags = list(grid(h))[:r+1]
            sides, cells = parts(p, h, tags)
            self.assertEqual({len(s) for s in cells}, {p**(2*r-1)})
            f, g = [set.union(*cells[:r], c) for c in cells[r:]]
            self.assertEqual(len(f), (r+1)*p**(2*r-1))
            for a, b in ((f, f), (g, g), (f, g)):
                self.assertEqual(list(translates(sides, a, b)), [(0,)*r] if a == b else [])
            for i in range(r):
                t = axis(r, i, h[i])
                lift = axis(r, i, p*h[i])
                self.assertEqual({add(x, t, sides) for x in cells[r]}, cells[r+1])
                for j, a in enumerate(cells):
                    if j != i:
                        self.assertEqual({add(x, lift, sides) for x in a}, a)
                        if j < r:
                            self.assertEqual({add(x, t, sides) for x in a}, a)

                before = modulo_counts(cells[i], i, p*h[i])
                self.assertEqual(set(before.values()), {1})
                moved = (add(x, t, sides) for x in cells[i])
                self.assertEqual(before, modulo_counts(moved, i, p*h[i]))

    def test_seven_entries_in_rank_three(self):
        p, r = 2, 3
        zero = (0,)*r
        tags = [zero]+[axis(r, i, 1) for i in range(r)]
        sides, a = parts(p, (p,)*r, tags)
        pattern = tags+[axis(r, i, 1+p*(p-1)) for i in range(r)]
        self.assertEqual(len(pattern), 7)
        matches = [list(translates(sides, pattern, set.union(*a[:r], c))) for c in a[r:]]
        self.assertEqual(matches, [[zero], []])

    def test_prescribed_colours_and_scalar_moments_differ(self):
        # Coordinate and diagonal tests can overlap in a scalar sum.
        # On C4 x C4 its fourth moments miss a distinction visible to two colours.
        points = list(grid((4, 4)))
        values = [{(x, y): int(x < 2)+int(y < 2)+int((x+y) % 2 == phase)
                   for x, y in points} for phase in (0, 1)]
        tables = [[[f[add(a, b, (4, 4))] for b in points] for a in points] for f in values]
        self.assertEqual(Counter(values[0].values()), Counter(values[1].values()))
        for order in range(1, 5):
            for rest in product(range(16), repeat=order-1):
                sums = [sum(row[0]*prod(row[i] for i in rest) for row in t) for t in tables]
                self.assertEqual(*sums)
        j = points.index((1, 1))
        self.assertEqual([sum(r[0]**2*r[j]**3 for r in t) for t in tables], [432, 420])
        self.assertEqual([sum(r[0] == r[j] == 3 for r in t) for t in tables], [1, 0])

    def test_square_exponent_slices(self):
        for p, r in ((3, 2), (5, 3)):
            n = p*p
            sides = (n,)*r
            a = [{x for x in grid(sides) if x[-1] % p == i+1 and x[i] < p}
                 for i in range(r-1)]
            b = {x for x in grid(sides) if x[-1] == r}
            c = [{x for x in grid(sides) if x[-1] % p == 0
                  and (x[-1]//p+sum(x[:-1])) % p == k} for k in (0, 1)]
            for diag in c:
                marks = set.union(b, *a, diag)
                sizes = Counter(x[-1] for x in marks)
                self.assertEqual([y for y in sizes if sizes[y] == prod(sides[:-1])], [r])
            for i in range(r):
                t = axis(r, i, p if i == r-1 else 1)
                self.assertEqual({add(x, t, sides) for x in c[0]}, c[1])
                for j, patch in enumerate(a+[b]):
                    if i != j:
                        self.assertEqual({add(x, t, sides) for x in patch}, patch)
                if i < r-1:
                    for patch in c+[b]+[u for j, u in enumerate(a) if j != i]:
                        self.assertEqual({add(x, axis(r, i, p), sides) for x in patch}, patch)
                    self.assertEqual({x[i] for x in a[i]}, set(range(p)))

    def test_four_term_rule_and_rank_budget(self):
        for n in (2, 4, 8, 16, 32, 64):
            self.assertEqual({(j+2) % n for j in range(1, n, 2)}, set(range(1, n, 2)))
            for k in range(0, n, 2):
                self.assertEqual((1+(k-1) % n) % n, k)
        # Check every pair of a demanding target and an off-axis primitive.
        for p, r in ((2, 2), (2, 3), (3, 2), (3, 3), (5, 2)):
            units = [v for v in range(p*p) if v % p]
            for z in grid((p*p,)*r):
                if sum(bool(x) for x in z) < 2 or not any(x % p for x in z):
                    continue
                for u in product(range(1, p), repeat=r):
                    self.assertLessEqual(min(term_count(p, z, u, v) for v in units), 2*r-1)


if __name__ == "__main__":
    unittest.main()
