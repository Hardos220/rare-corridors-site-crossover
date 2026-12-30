"""Finite comparisons with Cluff et al., J. Compos. Sci. 10 (2026), 119, §3.2.

Pixels wrap in both coordinates. The trivial equivalences are translation
and a simultaneous 180-degree rotation, without swapping the two phases.
"""
import unittest
from collections import Counter, defaultdict
from itertools import combinations, pairwise, product

from test_corridor_patch_exact import examples, point_counts, shifted


def orbit(a, width, height):
    return {frozenset(((r*x+i) % width, (r*y+j) % height) for x, y in a)
            for r in (-1, 1) for i in range(width) for j in range(height)}


def counts(a, width, height):
    return Counter(((x-u) % width, (y-v) % height) for (x, y), (u, v) in product(a, repeat=2))


def census4():
    pixels = list(product(range(4), repeat=2))

    def translates(a):
        return [sum(1 << ((x+i) % 4 + 4*((y+j) % 4)) for x, y in a) for i, j in pixels]

    def triples(t):
        return bytes((t[0] & u & v).bit_count() for u in t for v in t)

    seen = set()
    groups = defaultdict(lambda: defaultdict(list))
    for mask in range(1 << 16):
        if mask in seen:
            continue
        a = frozenset((x, y) for x, y in pixels if mask & (1 << (x+4*y)))
        t = translates(a)
        r = translates([(-x, -y) for x, y in a])
        seen.update(t+r)
        pairs = tuple((mask & u).bit_count() for u in t)
        # Inversion reindexes the triple tensor by (u,v) -> (-u,-v).
        # It need not preserve each individual entry.
        groups[pairs][min(triples(t), triples(r))].append(a)
    return len(seen), groups


def translations4(a):
    return {frozenset(shifted(4, a, i, j)) for i, j in product(range(4), repeat=2)}


def directed4():
    """Count from ordered triples of occupied points, retaining orientation."""
    seen = set()
    groups = defaultdict(list)
    offsets = list(product(range(4), repeat=4))
    for mask in range(1 << 16):
        if mask in seen:
            continue
        a = frozenset(divmod(k, 4) for k in range(16) if mask & (1 << k))
        seen.update(sum(1 << (4*x+y) for x, y in b) for b in translations4(a))
        table = point_counts(4, a)
        groups[bytes(table[p] for p in offsets)].append(a)
    return len(seen), groups


def copies(a, pattern):
    return sum(shifted(4, pattern, x, y) <= a for x, y in product(range(4), repeat=2))


SQUARE = {(0, 0), (0, 1), (1, 0), (1, 1)}
STAIR = {(0, 0), (0, 1), (1, 1), (1, 2)}
TEE_X = {(0, 0), (1, 0), (2, 0), (1, 1)}
TEE_Y = {(0, 0), (0, 1), (0, 2), (1, 1)}


def six(a):
    return {(x, y) for x, y in product(range(6), repeat=2) if x % 2 == int((x % 3, y) in a)}


FIRST = {(0, 0), (0, 1), (0, 2), (1, 0), (2, 5)}
SECOND = {(0, 0), (0, 1), (0, 2), (1, 1), (2, 3)}


class Microstructures(unittest.TestCase):
    def test_all_four_by_four(self):
        total, groups = census4()
        self.assertEqual(total, 65536)
        self.assertEqual(sum(len(v) for g in groups.values() for v in g.values()), 2302)
        self.assertEqual(len(groups), 1818)
        self.assertEqual(sum(map(len, groups.values())), 2299)
        half = Counter(sum(map(len, g.values())) for k, g in groups.items() if k[0] == 8)
        self.assertEqual(half, {1: 108, 2: 102, 4: 36})
        bad = {k: g for k, g in groups.items() if any(len(v) > 1 for v in g.values())}
        self.assertEqual(len(bad), 3)
        _, _, _, a, b = examples(2, 1)
        for u in ((2, 0), (0, 2), (2, 2)):
            key = tuple(8 if p == (0, 0) else 0 if p == u else 4
                        for p in product(range(4), repeat=2))
            (pair,) = bad[key].values()
            f, g = pair
            self.assertEqual(point_counts(4, f), point_counts(4, g))
            self.assertNotIn(g, orbit(f, 4, 4))
            if u == (2, 0):
                self.assertTrue(set(pair) & orbit(a, 4, 4))
                self.assertTrue(set(pair) & orbit(b, 4, 4))

    def test_minimum_fixed_four_point_samples(self):
        total, groups = directed4()
        self.assertEqual(total, 65536)
        self.assertEqual(Counter(map(len, groups.values())), {1: 4126, 2: 15})
        self.assertEqual(sum(map(len, groups.values())), 4156)
        pairs = [v for v in groups.values() if len(v) == 2]
        halves = set()
        for i, (a, b) in enumerate(pairs):
            for s in (a, b):
                self.assertEqual(len(s), 8)
                self.assertEqual(len(translations4(s)), 16)
            if b in translations4({(-x, -y) for x, y in a}):
                halves.add(i)
        self.assertEqual(len(halves), 12)
        rest = set(range(15))-halves

        def distinguishes(pattern):
            return {i for i, (a, b) in enumerate(pairs) if copies(a, pattern) != copies(b, pattern)}

        # Counts of mixed binary prescriptions have the same separating power
        # by inclusion-exclusion; repeated positions leave at most a triple.
        shapes = set()
        profile = Counter()
        for sample in combinations(product(range(4), repeat=2), 4):
            if frozenset(sample) in shapes:
                continue
            shapes.update(translations4(sample))
            hit = distinguishes(sample)
            profile[len(hit & halves), len(hit & rest)] += 1
        self.assertEqual(len(shapes), 1820)
        self.assertEqual(profile, {(0, 0): 38, (4, 0): 24, (6, 0): 48, (0, 2): 12})
        self.assertEqual(distinguishes(TEE_X) | distinguishes(TEE_Y), halves)
        self.assertEqual(distinguishes(SQUARE) | distinguishes(STAIR), rest)
        for s in (SQUARE, STAIR):
            self.assertIn({(-x % 4, -y % 4) for x, y in s}, translations4(s))

        # Inversion preserves connectivity. The only other pair missed by
        # the square has cuts in both directions in both periodic lifts.
        (diagonal,) = rest-distinguishes(SQUARE)
        for s in pairs[diagonal]:
            self.assertFalse(s & shifted(4, s, 2, 2))
            for axis in (s, {(y, x) for x, y in s}):
                self.assertTrue(any(all(not {(x, y), ((x+1) % 4, y)} <= axis for y in range(4))
                                    for x in range(4)))
        # A path with a nonzero period and separating cuts for the Ball pair.
        _, _, _, a, b = examples(2, 1)
        self.assertEqual([copies(mask, SQUARE) for mask in (a, b)], [0, 2])
        path = [(0, 0), (0, 1), (0, 2), (1, 2), (1, 3), (1, 4), (0, 4)]
        self.assertTrue(all((x % 4, y % 4) in a for x, y in path))
        self.assertTrue(all(abs(x-u)+abs(y-v) == 1 for (x, y), (u, v) in pairwise(path)))
        for axis in (b, {(y, x) for x, y in b}):
            self.assertTrue(any(all(not {(x, y), ((x+1) % 4, y)} <= axis for y in range(4))
                                for x in range(4)))

    def test_six_by_six_connectivity(self):
        f, g = six(FIRST), six(SECOND)
        torus = set(product(range(6), repeat=2))
        for field in (f, g):
            self.assertEqual(shifted(6, field, 3, 0), torus-field)
            self.assertEqual(sum(shifted(6, field, *t) == field for t in torus), 1)
        self.assertNotIn(g, orbit(f, 6, 6))
        self.assertEqual(counts(FIRST, 3, 6), counts(SECOND, 3, 6))
        self.assertEqual(counts(f, 6, 6), counts(g, 6, 6))
        # Direct triple intersections, including coincident offsets and zeros.
        for u, v in product(torus, repeat=2):
            self.assertEqual(*(len(a & shifted(6, a, *u) & shifted(6, a, *v)) for a in (f, g)))
        self.assertEqual([sum(shifted(6, SQUARE, *t) <= a for t in torus) for a in (f, g)], [3, 2])
        # In the first lift, empty edge cuts bound rectangles of side six.
        for j in range(6):
            self.assertFalse({(0, j), (1, j)} <= f)
            self.assertFalse({(j, 5), (j, 0)} <= f)
        # The second path goes from (4,0) to (4,6) and repeats vertically.
        path = [(4, 0), (3, 0), (3, 1), (3, 2), (4, 2), (4, 3), (4, 4), (4, 5), (4, 6)]
        self.assertTrue(all((x % 6, y % 6) in g for x, y in path))
        self.assertTrue(all(abs(x-u)+abs(y-v) == 1 for (x, y), (u, v) in pairwise(path)))

    def test_six_by_six_group_size(self):
        # A zero at (3,0) and half density force complementary halves.
        # The alternating column sum squared fixes the number of exceptions
        # on 3 x 6 to 5 or 13; shifting by three exchanges the two choices.
        f = six(FIRST)
        pairs = counts(f, 6, 6)
        self.assertEqual(sum((-1)**i*v for (i, _), v in pairs.items()), 8**2)
        self.assertEqual([k for k in range(19) if (18-2*k)**2 == 8**2], [5, 13])
        small = list(product(range(3), range(6)))
        wanted = counts(FIRST, 3, 6)
        for i, j in product(range(6), repeat=2):
            self.assertEqual(pairs[i, j], 9+(-1)**i*(2*wanted[i % 3, j]-1))
        # Translate an exception to the origin, without switching phase.
        both = orbit(FIRST, 3, 6) | orbit(SECOND, 3, 6)
        for rest in combinations(small[1:], 4):
            a = frozenset(((0, 0), *rest))
            self.assertEqual(counts(a, 3, 6) == wanted, a in both)
        # Another class at the same density has at least three members.
        larger = [six({(0, 0), (0, 1), (0, 2), (1, k), (1, k+3)}) for k in range(3)]
        for x, y in combinations(larger, 2):
            self.assertNotIn(y, orbit(x, 6, 6))
            self.assertEqual(counts(x, 6, 6), counts(y, 6, 6))


if __name__ == "__main__":
    unittest.main()
