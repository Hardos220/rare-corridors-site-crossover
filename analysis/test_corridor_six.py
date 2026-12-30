"""Small independent checks for the six-by-six census in Section 11.2."""
import unittest
from collections import Counter
from itertools import combinations, pairwise, product
from math import comb, gcd

import corridor_six as six
import corridor_six_audit as audit
import corridor_six_observations as observations
import corridor_six_selection as selection
import corridor_six_summary as summary
from test_corridor_microstructures import FIRST, SECOND
from test_corridor_microstructures import six as field
from test_corridor_patch_exact import examples, shifted


def encode(points):
    return sum(1 << (x+6*y) for x, y in points)


def torus_sizes(n, points):
    unseen = set(points)
    sizes = []
    while unseen:
        queue = [unseen.pop()]
        for x, y in queue:
            for a, b in ((x, y+1), (x, y-1), (x+1, y), (x-1, y)):
                if (a % n, b % n) in unseen:
                    queue.append((a % n, b % n))
                    unseen.remove(queue[-1])
        sizes.append(len(queue))
    return sorted(sizes)


def support_lines(h):
    axes = ((1, 0), (0, 1), (1, 1), (1, 2))
    return sum(len({sum(int(h[i]) for i in range(9) if (a*(i % 3)+b*(i//3)) % 3 == r)
                    for r in range(3)}) > 1 for a, b in axes)


class SixCheck(unittest.TestCase):
    def test_representatives(self):
        profiles = six.profiles()
        self.assertEqual((len(profiles), sum(profiles.values())), (109, 24875))
        self.assertEqual(len(set(six.AFFINE)), 432)
        self.assertEqual(sum(v for k, v in profiles.items() if all(c in "024" for c in k)), 3**9)
        self.assertEqual(sum(v for k, v in profiles.items() if all(c in "13" for c in k)), 2**9)
        all_profiles = set()
        for h, n in profiles.items():
            if len({int(c) % 2 for c in h}) == 2:
                self.assertLessEqual(support_lines(h), 2)
            images = {six.image(h, p) for p in six.AFFINE}
            images.update({v.translate(six.FLIP) for v in images})
            self.assertTrue(all_profiles.isdisjoint(images))
            all_profiles.update(images)
            self.assertEqual(len(images), n)
            forms = list(summary.orientations(h, n))
            periods = sum(six.image(h, p) == h for p in six.SHIFTS)
            self.assertEqual(len(forms)*9, n*periods)
        self.assertEqual(sum(six.burnside(h)[0]*v for h, v in profiles.items()), 986411008)
        self.assertEqual(sum(six.burnside(h)[0] for h in profiles), 23523607)

    def test_directed_patterns(self):
        points = list(product(range(6), repeat=2))
        for r, expect in enumerate((1, 19, 201), 1):
            reps = {min(tuple(sorted(((x-i) % 6, (y-j) % 6) for x, y in p)) for i, j in p)
                    for p in combinations(points, r)}
            self.assertEqual(len(reps), expect)

    def test_translation_and_halfturn_orbit_totals(self):
        # Enumerate cycles directly rather than classifying orders of shifts.
        fixes = Counter()
        for sign, i, j in product((1, -1), range(6), range(6)):
            remaining = set(product(range(6), repeat=2))
            cycles = 0
            while remaining:
                x, y = next(iter(remaining))
                cycles += 1
                while (x, y) in remaining:
                    remaining.remove((x, y))
                    x, y = (sign*x+i) % 6, (sign*y+j) % 6
            fixes[sign] += 1 << cycles
        self.assertEqual(fixes[1], 36*1908897152)
        self.assertEqual(sum(fixes.values()), 72*954677952)

    def test_masks_and_linear_images(self):
        a, b = [encode(field(s)) for s in (FIRST, SECOND)]
        self.assertEqual(six.triple(a), six.triple(b))
        self.assertEqual(summary.refine([a, b], 4), [])
        self.assertEqual([summary.unbounded(m) for m in (a, b)], [False, True])
        self.assertEqual([summary.square(m) for m in (a, b)], [3, 2])
        for mat in six.GL:
            p = six.affine(mat)
            lifted = summary.lift(p)
            x, y = (summary.permute(m, lifted) for m in (a, b))
            self.assertEqual(six.triple(x), six.triple(y))
            self.assertEqual(six.profile(x), six.image(six.profile(a), p))
            self.assertEqual(six.triple(x ^ six.ALL), six.triple(y ^ six.ALL))
        self.assertEqual(summary.permute(a, summary.INVERT),
                         encode({(-x % 6, -y % 6) for x, y in field(FIRST)}))
        for i, m in enumerate(six.translated(a)):
            self.assertEqual(m, encode({((x-i) % 6, (y-i//6) % 6) for x, y in field(FIRST)}))

    def test_periodic_counts_on_small_profiles(self):
        for h in ("000000002", "000000011", "000111222", "000222222"):
            cells = [[(i % 3+3*x, i//3+3*y) for x, y in product(range(2), repeat=2)] for i in range(9)]
            selections = [list(combinations(cell, int(n))) for cell, n in zip(cells, h)]
            seen = set()
            count = 0
            for values in product(*selections):
                m = encode([s for value in values for s in value])
                seen.add(min(six.translated(m)))
                count += 1
            self.assertEqual(six.burnside(h), (count, len(seen)))
            self.assertLessEqual(len(seen), comb(36, sum(map(int, h))))

    def test_all_two_by_two_words_do_not_decide_connectivity(self):
        def words(s):
            return Counter(tuple(((x+i) % 6, (y+j) % 6) in s for i, j in product(range(2), repeat=2))
                           for x, y in product(range(6), repeat=2))

        f, g = [{(x, (x+y) % 6) for x, y in field(t)} for t in (FIRST, SECOND)]
        self.assertEqual(six.triple(encode(f)), six.triple(encode(g)))
        self.assertEqual(words(f), words(g))
        self.assertEqual([audit.squares(s) for s in (f, g)], [2, 2])
        path = [(4, 0), (4, 1), (4, 2), (4, 3), (3, 3), (3, 4), (3, 5), (4, 5), (4, 6)]
        self.assertTrue(all((x % 6, y % 6) in f for x, y in path))
        self.assertTrue(all(abs(x-u)+abs(y-v) == 1 for (x, y), (u, v) in pairwise(path)))
        for j in range(6):
            self.assertFalse({(0, j), (1, j)} <= g)
            self.assertFalse({(j, 5), (j, 0)} <= g)
        self.assertEqual([audit.infinite(s) for s in (f, g)], [True, False])

    def test_no_one_fixed_four_point_supplement_at_six(self):
        matrices = [(0, 1, 1, 0), (0, 5, 1, 0), (1, 0, 0, 1), (1, 0, 0, 5),
                    (1, 0, 2, 5), (1, 1, 1, 0), (2, 3, 1, 4)]
        # Pin one of the four occupied sites to the origin by translation.
        remaining = [1 | (1 << i) | (1 << j) | (1 << k)
                     for i, j, k in combinations(range(1, 36), 3)]
        self.assertEqual(len(remaining), 6545)
        for mat, size in zip(matrices, (2496, 1472, 536, 288, 128, 12, 0), strict=True):
            a, b, c, d = mat
            self.assertEqual(gcd(a*d-b*c, 6), 1)
            f, g = [audit.move(field(t), *mat) for t in (FIRST, SECOND)]
            self.assertEqual(six.triple(f), six.triple(g))
            u, v = audit.points(f), audit.points(g)
            self.assertNotEqual(audit.infinite(u), audit.infinite(v))
            self.assertEqual([summary.unbounded(m) for m in (f, g)], [audit.infinite(u), audit.infinite(v)])
            first, second = audit.translations(u), audit.translations(v)
            self.assertEqual([len(first), len(second)], [36, 36])
            remaining = [p for p in remaining if
                         sum(p & x == p for x in first) != sum(p & x == p for x in second)]
            self.assertEqual(len(remaining), size)

    def test_inflation_preserves_complete_words_and_point_triples(self):
        def data(source, b):
            n = 6*b
            torus = list(product(range(n), repeat=2))
            coarse = {(x, (x+y) % 6) for x, y in field(source)}
            mask = {(x, y) for x, y in torus if (x//b, y//b) in coarse}
            words = Counter(tuple(((x+i) % n, (y+j) % n) in mask
                                  for i, j in product(range(b+1), repeat=2)) for x, y in torus)
            tr = [sum(1 << (x+n*y) for x, y in shifted(n, mask, i, j)) for i, j in torus]
            self.assertEqual(len(set(tr)), n*n)
            return words, [(tr[0] & s & t).bit_count() for s, t in product(tr, repeat=2)]

        for b in (2, 3):
            self.assertEqual(data(FIRST, b), data(SECOND, b))

    def test_complement_preserves_ambiguity_but_can_change_connectivity(self):
        rows = {16: Counter(), 20: Counter()}
        for k, flip in ((16, 0), (20, six.ALL)):
            pair = [m ^ flip for m in (21864970356, 31236058320)]
            self.assertEqual(six.triple(pair[0]), six.triple(pair[1]))
            self.assertEqual([m.bit_count() for m in pair], [k, k])
            self.assertEqual(len(set().union(*(set(six.translated(m)) for m in pair))), 72)
            states = [audit.infinite(audit.points(m)) for m in pair]
            self.assertEqual(states, [summary.unbounded(m) for m in pair])
            summary.add(rows[k], 72, 2, list(map(summary.square, pair)), states, 1)
        self.assertEqual([rows[k]["mixed_tables"] for k in (16, 20)], [1, 0])
        summary.check_complements(rows)
        rows[20]["size_2"] += 1
        with self.assertRaisesRegex(ValueError, "multiplicities"):
            summary.check_complements(rows)

    def test_torus_statistics_and_plane_lifts(self):
        a, b = examples(2, 1)[-2:]
        self.assertEqual([torus_sizes(4, f) for f in (a, b)], [[8], [2, 6]])
        pair = [field(t) for t in (FIRST, SECOND)]
        self.assertEqual([audit.infinite(f) for f in pair], [False, True])
        for f in pair:
            m = encode(f)
            old = audit.descriptors(f)
            self.assertEqual(old, ((18,), selection.pairs(m), (18, 8, 4, 0, 0, 0, 18, 12, 8, 4, 2, 0)))
            for v in (m, six.ALL ^ m):
                self.assertEqual(observations.measure(v), (*old, audit.squares(f)))
        for b in (1, 2, 3):
            n = 6*b
            tables = []
            for f in pair:
                fine = {(b*x+i, b*y+j) for x, y in f for i, j in product(range(b), repeat=2)}
                self.assertEqual(torus_sizes(n, fine), [18*b*b])
                tables.append([sum(all(((x+i*t) % n, (y+j*t) % n) in fine for t in range(r))
                                   for x, y in fine) for i, j in ((0, 1), (1, 0)) for r in range(1, n+1)])
            self.assertEqual(*tables)

    def test_projected_pair_compatibility(self):
        for h in ("000222222", "011122122", "022222222", "111113133", "222222222"):
            self.assertEqual(selection.compatible(h), [h])
        self.assertEqual(selection.compatible("112223223"), ["112223223", "122122233"])
        for h in ("000000002", "000000011", "000222222", "011122122"):
            count, total = selection.halfturn_orbits(h)
            self.assertEqual(count, six.burnside(h)[0])
            self.assertLessEqual(total, six.burnside(h)[1])
        # Independent grouping on one complete six-cell profile.
        h = "000222222"
        cells = [[i % 3+3*x+6*(i//3+3*y) for x, y in product(range(2), repeat=2)] for i in range(3, 9)]
        seen = set()
        groups = Counter()
        for chosen in product(*(combinations(cell, 2) for cell in cells)):
            m = sum(1 << bit for pair in chosen for bit in pair)
            if m in seen:
                continue
            seen.update(six.translated(m))
            seen.update(six.translated(summary.permute(m, summary.INVERT)))
            groups[selection.pairs(m)] += 1
        self.assertEqual(selection.halfturn_orbits(h), (6**6, sum(groups.values())))
        self.assertEqual(max(groups.values()), 6)


if __name__ == "__main__":
    unittest.main()
