"""Finite controls for the counting lemma and joint observation in Sections 10.13–10.15."""
import unittest
from collections import Counter, deque
from fractions import Fraction as Q
from itertools import combinations, pairwise, product
from math import gcd, lcm

from test_corridor_joint import costs
from test_corridor_mixed import MixedLanes
from test_corridor_stairs import graph_words
from test_corridor_triples import run_winds


def single_bridge_columns(a, k):
    """Lift the centre intervals directly in each column, including across x=0."""
    n, m, w = a.n, a.m, a.w
    for x in range(n):
        turn, col = divmod(x-k*a.g[0]+a.half, n)
        bank = (k-turn) % m if col < 2*a.half else None
        runs = {}
        for j in range(m):
            if bank == (j-1) % m:
                continue
            if j <= w+1 and 0 <= x-n//3 < min(j, w):
                continue
            runs[j] = a.band(x, j)[0], a.band(x, j+(j == bank))[1]
        yield runs


def geodesic(x, y):
    """Triangular coordinates, starting one step from the first centre."""
    a, b = 1, 0
    path = [(a, b)]
    for dx, dy in [(1, 0), (0, 1)]*(x-y)+[(0, 1)]*(3*y):
        a, b = a+dx, b+dy
        path.append((a, b))
    return path


def zero_visits(path):
    return [(a, b) for a, b in path if (a-b) % 3 == 0]


def bypass(path, missing):
    result = []
    for a, b in path:
        if (a, b) in missing:
            result.extend([(a+1, b-1), (a+1, b)])
        else:
            result.append((a, b))
    return result


def read_pairs(n, field, x, y, s):
    """Read each word in its cheaper histogram, without joining corresponding roots."""
    r = (7*n+11)//12+4*s+1
    torus = set(product(range(n), repeat=2))
    graphs = []
    for deleted in (field, torus-field):
        # Store only two separate multisets. Outer and inner balls have the same root.
        graphs.append(Counter(zip(graph_words(n, deleted, r), graph_words(n, deleted, r-1), strict=True)))
    path = geodesic(x, y)
    visits = zero_visits(path)
    squares = [(a-b, a+2*b) for u, v in [(0, 0), (x, y)]
               for a in range(u-s, u+s+1) for b in range(v-s, v+s+1)]
    tests = list(dict.fromkeys(squares+visits))

    def shifted(a, b, i, j):
        return (i+(2*a+b)//3) % n, (j+(b-a)//3) % n

    truth = Counter(tuple(shifted(a, b, i, j) in field for a, b in tests) for i, j in torus)
    observed = Counter()
    branches = set()
    words = product((0, 1), repeat=len(tests)) if not s else truth
    for word in words:
        if len(set(word)) == 1:
            continue
        bits = dict(zip(tests, word, strict=True))
        use_other = 2*sum(bits[p] for p in visits) > y
        missing = {p for p in tests if bits[p] != use_other}
        walk = bypass(path, missing)
        root = walk[len(walk)//2]

        def mask(positions, radius, centre=root):
            return sum(1 << ((a-centre[0]+radius)*(2*radius+1)+b-centre[1]+radius)
                       for a, b in set(positions))

        neighbours = {(a, b-1) if (a, b) in visits else (a+1, b) for a, b in tests}
        check = mask(neighbours, r-1)
        present = mask(bits.keys()-missing, r)
        absent = mask(missing, r)
        count = sum(num for (outer, inner), num in graphs[use_other].items()
                    if inner & check == check and outer & present == present and not outer & absent)
        if count:
            branches.add(use_other)
            observed[word] = count
    observed[(1,)*len(tests)] = len(field)-sum(num for word, num in observed.items() if word[0])
    observed[(0,)*len(tests)] = n*n-sum(observed.values())
    return observed, truth, branches


STEPS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def arm(x, y):
    """Always start and end at the e1 neighbour, even after rotating a displacement."""
    h, d = costs(x, y)
    straight = 3*(h-d)
    pairs = (d-straight)//2
    for (i, j), (k, l), (u, v) in product(STEPS, repeat=3):
        if (i-j) % 3 != 1 or (k-l) % 3 != 2:
            continue
        if (pairs*(i+k)+straight*u, pairs*(j+l)+straight*v) != (x-y, x+2*y):
            continue
        path = [(1, 0)]
        for a, b in [(i, j), (k, l)]*pairs+[(u, v)]*straight:
            path.append((path[-1][0]+a, path[-1][1]+b))
        return path
    raise AssertionError("missing decomposition")


def read_tree(n, field, ends):
    """Count *all* binary words, even absent ones, on three arms in the two histograms."""
    def position(a, b):
        return ((2*a+b)//3 % n, (b-a)//3 % n)

    r = (14*n+18)//19+2
    graphs = []
    torus = set(product(range(n), repeat=2))
    for deleted in (field, torus-field):
        graphs.append(Counter(zip(graph_words(n, deleted, r), graph_words(n, deleted, r-1), strict=True)))
    paths = [arm(*end) for end in ends]
    checks = {}
    for path in paths:
        a, b = path[-1]
        checks.setdefault(position(a-1, b), ((a-1, b), (a, b)))
    for path in paths:
        for prev, point in pairwise(path):
            if (point[0]-point[1]) % 3 == 0:
                checks.setdefault(position(*point), (point, prev))
    truth = Counter(tuple(((x+i) % n, (y+j) % n) in field for x, y in checks) for i, j in torus)
    branches = set()
    observed = Counter()
    for word in product((False, True), repeat=len(checks)):
        if len(set(word)) == 1:
            continue
        bits = dict(zip(checks, word, strict=True))

        def tree(other, data=bits):
            walks = []
            for path in paths:
                walk = []
                for idx, (a, b) in enumerate(path):
                    if (a-b) % 3 or data[position(a, b)] == other:
                        walk.append((a, b))
                        continue
                    dx, dy = path[idx+1][0]-a, path[idx+1][1]-b
                    k = STEPS.index((dx, dy))
                    for step in ((k+2) % 6, (k+1) % 6):
                        u, v = STEPS[step]
                        walk.append((a+u, b+v))
                if not all((c-a, d-b) in STEPS for (a, b), (c, d) in pairwise(walk)):
                    raise AssertionError("broken bypass")
                walks.append(walk)
            left, right, _ = sorted(walks, key=len, reverse=True)
            line = left[::-1]+right[1:]
            return len(line)-1, other, line[len(line)//2]

        diameter, other, (i, j) = min(tree(False), tree(True))
        if diameter > 2*(r-1):
            raise AssertionError("tree too large")

        def bit(a, b, radius, x=i, y=j):
            if max(abs(a-x), abs(b-y)) > radius:
                raise AssertionError("test outside graph-ball window")
            return 1 << ((a-x+radius)*(2*radius+1)+b-y+radius)

        reached = present = absent = 0
        for key, (p, neighbour) in checks.items():
            reached |= bit(*neighbour, r-1)
            if bits[key] != other:
                absent |= bit(*p, r)
            else:
                present |= bit(*p, r)
        hits = sum(num for (outer, inner), num in graphs[other].items()
                   if inner & reached == reached and outer & present == present and not outer & absent)
        if hits:
            branches.add(other)
            observed[word] = hits
    observed[(True,)*len(checks)] = len(field)-sum(num for word, num in observed.items() if word[0])
    observed[(False,)*len(checks)] = n*n-sum(observed.values())
    return observed, truth, branches


class PatchPairTests(unittest.TestCase):
    def test_equal_squares_continue_to_the_sublattice(self):
        # Check connectivity of each lattice class through the margin in a finite box.
        for u, v in [((2, 3), (3, 4)), ((4, 4), (4, -4)), ((-3, 4), (2, -1)), ((1, 4), (-1, 3))]:
            det = abs(u[0]*v[1]-u[1]*v[0])
            length = max(map(abs, u+v))
            radius = 12*length
            classes = {}
            for a, b in product(range(-length, length+1), repeat=2):
                key = (a*v[1]-b*v[0]) % det, (b*u[0]-a*u[1]) % det
                classes.setdefault(key, (a, b))
            self.assertEqual(len(classes), det)
            reached = set(classes.values())
            queue = deque(reached)
            while queue:
                a, b = queue.popleft()
                for dx, dy in (u, v):
                    for sign in (-1, 1):
                        z = a+sign*dx, b+sign*dy
                        if max(map(abs, z)) <= radius and z not in reached:
                            queue.append(z)
                            reached.add(z)
            self.assertTrue(set(product(range(-10*length, 10*length+1), repeat=2)) <= reached)

    def test_line_extensions_and_composite_period(self):
        words = [word for size in range(1, 7) for word in product(range(2), repeat=size)]
        for a, b in combinations(words, 2):
            if (a*12)[:12] == (b*12)[:12]:
                self.assertEqual(a*len(b), b*len(a))
        # Four rows can have different short periods, none of which is global.
        periods = (6, 10, 15, 7)
        n = lcm(*periods)
        self.assertEqual(n, 210)
        shifts = {tuple(t % p for p in periods) for t in range(n)}
        for labels in product(*(range(p) for p in periods)):
            pairwise = all((labels[i]-labels[j]) % gcd(periods[i], periods[j]) == 0
                           for i, j in combinations(range(len(periods)), 2))
            self.assertEqual(pairwise, labels in shifts)

    def test_geodesic_and_complementary_lengths(self):
        for x in range(10):
            for y in range(x+1):
                path = geodesic(x, y)
                self.assertEqual(path[-1], (x-y+1, x+2*y))
                visits = zero_visits(path)
                self.assertEqual(len(visits), y)
                for bits in product((0, 1), repeat=y):
                    choice = 2*sum(bits) > y
                    missing = {p for p, state in zip(visits, bits, strict=True) if state != choice}
                    walk = bypass(path, missing)
                    self.assertEqual(len(walk)-1, 2*x+y+min(sum(bits), y-sum(bits)))
                    self.assertLessEqual(6*(len(walk)-1), 7*(2*x+y))
                    self.assertFalse(set(walk) & missing)
                    self.assertTrue(all(max(abs(a-c), abs(b-d), abs(a+b-c-d)) == 1
                                        for (a, b), (c, d) in pairwise(walk)))

    def test_two_unlabelled_histograms(self):
        for n, x, y, s in [(6, 2, 2, 0), (7, 3, 1, 0), (9, 3, 3, 0), (8, 3, 2, 1)]:
            field = {(a, b) for a, b in product(range(n), repeat=2) if (2*a*a+b) % 5 < 2}
            for deleted in (field, set(product(range(n), repeat=2))-field):
                observed, truth, branches = read_pairs(n, deleted, x, y, s)
                self.assertEqual(observed, truth)
                self.assertEqual(branches, {False, True})

    def test_common_start_in_all_sectors(self):
        for x, y in product(range(-8, 9), repeat=2):
            path = arm(x, y)
            h, d = costs(x, y)
            self.assertEqual((path[0], path[-1]), ((1, 0), (1+x-y, x+2*y)))
            self.assertEqual((len(path)-1, len(zero_visits(path))), (d, h-d))
            self.assertTrue(all(path[k-1][0]+path[k+1][0] == 2*a and path[k-1][1]+path[k+1][1] == 2*b
                                for k, (a, b) in enumerate(path) if (a-b) % 3 == 0))

    def test_unlabelled_triples_from_trees(self):
        for n, ends in [(7, [(1, 1), (1, -2), (-2, 1)]), (8, [(0, 0), (2, 1), (2, 1)]),
                        (9, [(1, 1), (2, 2), (-1, -1)]), (19, [(4, 4), (0, 0), (-4, -4)])]:
            rows = [costs(*z) for z in ends]
            self.assertLessEqual(19*max(sum(a)+sum(b) for a, b in combinations(rows, 2)), 56*n)
            self.assertLessEqual(19*(sum(h for h, _ in rows)+max(d for _, d in rows)), 56*n)
            field = {(a, b) for a, b in product(range(n), repeat=2) if (a*a+3*b) % 7 < 3}
            observed, truth, branches = read_tree(n, field, ends)
            self.assertEqual(observed, truth)
            self.assertEqual(branches, {False, True})

    def test_all_three_calibrations(self):
        for slope, m in product((5, 8, 11, 101), (20, 53, 1001)):
            c = slope-Q(1, m)
            steps = [(1, 1), (2, -1), (1, -2)]
            forms = [(2, 2, 1/(c+1)), (2, 0, 1/(2*c-1)), (1/(c-1), -2+1/(c-1), 1/(c-1))]
            for (x, y), (a, b, mul) in zip(steps, forms, strict=True):
                self.assertLessEqual(max(abs(a), abs(b), abs(a-b)), 2)
                i, j = a-c*mul, b-mul
                self.assertEqual(i*x+j*y, 3)
                self.assertTrue(all(abs(i*u+j*v) <= 3 for u, v in steps))
                self.assertGreaterEqual(a*x+b*y, 4-1/(c-1))
            self.assertEqual(sorted(max(abs(x-y), abs(x+2*y), abs(2*x+y))
                                    for x, y in product(range(-5, 8, 3), repeat=2))[:4], [3, 3, 3, 6])

    def test_family_seams_and_bypass(self):
        for n, slope in [(1201, 5), (1260, 8), (1327, 11)]:
            a = MixedLanes(n, 10, 2, slope=slope)
            for x, j in product(range(-20, 60), range(-2, 5)):
                lo, hi = a.band(x, j)
                self.assertEqual(a.band(x+n, j-1), (lo-slope*n, hi-slope*n))
                self.assertEqual(a.band(x+a.g[0], j+1), (lo+a.g[1], hi+a.g[1]))
                self.assertLessEqual(hi+a.w, min(a.band(x+t, j+1)[0] for t in (-1, 0, 1)))
            for k in range(3):
                columns = list(single_bridge_columns(a, k))
                long = Counter(x for x, col in enumerate(columns) for lo, hi in col.values()
                               if 4*a.m*(hi-lo) > 5*n)
                self.assertEqual(long, Counter((k*a.g[0]+t) % n for t in range(-a.half, a.half)))
                self.assertEqual(run_winds(a, columns, max(1, k)), k == 0)
                self.assertTrue(run_winds(a, columns, k+1))


if __name__ == "__main__":
    unittest.main()
