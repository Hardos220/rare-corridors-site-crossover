"""Exact finite checks for ambient balls, sparse deletions and prime-power recovery."""
import unittest
from collections import Counter, deque
from itertools import combinations, permutations, product
from math import isqrt

from test_corridor_triples import (
    ball_count,
    column_runs,
    constraints,
    placements,
    run_winds,
    turn_word,
)
from test_corridor_winding import Lanes


def ambient_lifts(a, b):
    """Unit cell corners in triangular coordinates modulo (3,3), (-3,6)."""
    return [(x, y) for x, y in product(range(-4, 4), repeat=2)
            if (x-a) % 3 == 0 and (x-y-a+b) % 9 == 0 and -5 <= x+y <= 3]


def ambient_cover(first, second, forms):
    """Rule out failure of every candidate lift on the *continuous* unit cell."""
    choices = []
    for left, right in product(first, second):
        tests = []
        for row, rhs in forms:
            limit = rhs-sum(x*y for x, y in zip(row, left+right, strict=True))
            if limit < sum(min(0, x) for x in row):
                break
            if limit < sum(max(0, x) for x in row):
                tests.append((*row, limit))
        else:
            choices.append(tests)

    def incompatible(group):
        rows = list(zip(*group, strict=True))
        return sum(max(0, sum(col)) for col in rows[:4]) <= sum(rows[4])

    pending = [()]
    for count, tests in enumerate(sorted(choices, key=len), 1):
        pending = [old+(test,) for old in pending for test in tests
                   if not any(incompatible(sub+(test,)) for k in range(1, len(old)+1)
                              for sub in combinations(old, k))]
        if not pending:
            return count
    raise AssertionError(f"unproved cell: {first}, {second}")


def norm(x, y):
    return max(abs(x), abs(y), abs(x+y))


def deck(n, sites):
    return Counter(((x-z) % n, (y-w) % n, (v-z) % n, (u-w) % n)
                   for (z, w), (x, y), (v, u) in product(sites, repeat=3))


def directions(p, n, classes):
    """Test support at primitive frequencies using Φ_(p^a) over the integers."""
    m = n//p
    seen = set()
    for i, j in product(range(n), repeat=2):
        if i % p == j % p == 0:
            continue
        for sites in classes:
            coeff = Counter((x*i+y*j) % n for x, y in sites)
            if any(coeff[k] != coeff[(k+m) % n] for k in range(n)):
                seen.add(j*pow(i, -1, p) % p if i % p else p)
                break
    return seen


class RecoveryTests(unittest.TestCase):
    def test_ambient_triples_continuous_cover(self):
        forms = list(constraints())
        reps = [ambient_lifts(i, j) for i, j in product(range(3), range(9))]
        counts = Counter(ambient_cover(a, b, forms) for a, b in product(reps, repeat=2))
        self.assertEqual(counts, {1: 643, 2: 62, 3: 15, 4: 7, 5: 2})
        # In A,B coordinates any other lift of (1,0) costs at least 4.
        self.assertEqual(min(norm(1+3*i-3*j, 1+3*i+6*j)
                             for i, j in product(range(-2, 3), repeat=2) if i or j), 4)

    def test_horizontal_periods_and_arc_order(self):
        for n, mid in product((2017, 2040, 2059), (3, 7)):
            lanes = Lanes(n, 20, 3, horizontal=True)
            positions = list(placements(lanes, mid))
            x0, x1, x2 = [x for x, _, _ in positions]
            self.assertEqual(x0, 0)
            self.assertGreater(n-x2, max(x1, x2-x1))
            self.assertEqual(positions[-1], tuple(a+b for a, b in zip(
                positions[1], list(placements(lanes, 10-mid))[1], strict=True)))
            for x, j in product(range(-110, 110), (-7, -3, 0, 1, 4, 8)):
                lo, hi = lanes.gap(x, j)
                self.assertEqual((lo, hi), lanes.gap(x+n, j-1))
                self.assertEqual((lo+n, hi+n), lanes.gap(x, j+lanes.m))
                self.assertLessEqual(lo, min(lanes.gap(x+t, j)[1] for t in range(-2, 3))-3)
                for dx, dy, k in positions:
                    self.assertEqual(lanes.gap(x+dx, j+k), (lo+dy, hi+dy))
            for a, b in product(range(4), repeat=2):
                table = [[3], [b, 3], [a]] if mid == 3 else [[b], [a, 3], [3]]
                self.assertEqual(turn_word(lanes, mid, a, b), table)

    def test_horizontal_groups_across_seams(self):
        lanes = Lanes(1301, 20, 2, horizontal=True)
        for mid, k in product((3, 7), (0, 1, 2)):
            a, b = (k, 2) if mid == 3 else (2, k)
            columns = list(column_runs(lanes, mid, a, b))
            self.assertEqual(run_winds(lanes, columns, max(k, 1)), k == 0)
            self.assertTrue(run_winds(lanes, columns, k+1))

    def test_transverse_offsets_and_detours(self):
        # A geodesic is monotone in one of the three triangular coordinates.
        axes = [(1, 0), (0, 1), (1, 1)]
        for a, b in axes:
            dx, dy = 3*b, -3*a
            x, y = (2*dx+dy)//3, (dy-dx)//3
            self.assertEqual((a*dx+b*dy, norm(x, y)), (0, 2))
            for n in (7, 8, 9, 11):
                self.assertEqual(len({(i*x % n, i*y % n) for i in range(n)}), n)

        ring = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
        for i, j in permutations(range(6), 2):
            self.assertLessEqual(min((i-j) % 6, (j-i) % 6), 3)
        # Check the actual paths in the infinite mosaics, without wrapping BFS.
        for n in (9, 13):
            missing = {(i, (i+1) % n) for i in range(n)}
            for offset in (0, n-1):
                distances = {(0, 0): 0}
                q = deque(distances)
                while q:
                    a, b = q.popleft()
                    if distances[a, b] >= n+5*(isqrt(len(missing))+1):
                        continue
                    for dx, dy in ring:
                        x, y = a+dx, b+dy
                        if (x, y) in distances:
                            continue
                        i, j = 1+x+offset, y+offset
                        if (i-j) % 3 == 0 and ((2*i+j)//3 % n, (j-i)//3 % n) in missing:
                            continue
                        distances[x, y] = 1+distances[a, b]
                        q.append((x, y))
                for x, y in product(range(-n, n+1), repeat=2):
                    if (x-y) % 3 == 0 and norm(x, y) < n:
                        self.assertLessEqual(distances[x, y], norm(x, y)+5*(isqrt(len(missing)-1)+1))

    def test_odd_prime_power_needs_more_than_point_triples(self):
        p, n = 3, 9
        torus = list(product(range(n), repeat=2))
        fields = [{(x, y) for x, y in torus if (
            ((x+s) % n)//p == 0 if y % p == 0 else y//p == x*x % p)} for s in (0, 1)]
        self.assertEqual(deck(n, fields[0]), deck(n, fields[1]))
        self.assertEqual([ball_count(n, f, [(0, 0), (1, 0), (0, 1), (1, 1)])
                          for f in fields], [5, 3])
        for f in fields:
            self.assertEqual(sum({((x+i) % n, (y+j) % n) for x, y in f} == f for i, j in torus), 1)
            self.assertEqual(directions(p, n, [f]), {0, p})
            reps = [min(((a, b) for a, b in product(range(-2, 3), repeat=2)
                         if (a-i) % p == (b-j) % p == 0), key=lambda v: norm(*v))
                    for i, j in product(range(p), repeat=2)]
            classes = {}
            for x, y in torus:
                word = tuple(((x+i) % n, (y+j) % n) in f for i, j in reps)
                classes.setdefault(word, []).append((x, y))
            self.assertGreaterEqual(len(directions(p, n, classes.values())), 3)

    def test_prime_power_phase_relations(self):
        # Representatives along the three directions need only unit multiples.
        for p, n in ((3, 9), (5, 25), (3, 27)):
            units = [i for i in range(1, n) if i % p]
            self.assertTrue(all(any(t-s in (1, 2) for s in units if s < t) for t in units[1:]))
            basis = ((1, 0), (0, 1), (1+p, 1+2*p))
            for x, y in product(range(n), repeat=2):
                if x % p == y % p == 0:
                    continue
                u, v = [r for r in basis if (r[0]*y-r[1]*x) % p][:2]
                inv = pow(u[0]*v[1]-u[1]*v[0], -1, n)
                a, b = (x*v[1]-y*v[0])*inv % n, (y*u[0]-x*u[1])*inv % n
                self.assertTrue(a % p and b % p)
                self.assertEqual(tuple((a*i+b*j) % n for i, j in zip(u, v, strict=True)), (x, y))


if __name__ == "__main__":
    unittest.main()
