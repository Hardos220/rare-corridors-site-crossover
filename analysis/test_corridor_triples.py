"""Finite covering proof and controls for three changes to the winding array."""
import unittest
from collections import Counter
from itertools import combinations, permutations, product

from test_corridor_stairs import graph_words
from test_corridor_winding import Lanes


def constraints():
    """Half-spaces for three points 0, (a,b), (c,d) to have radius at most 2."""
    points = [((0, 0, 0, 0), (0, 0, 0, 0)),
              ((1, 0, 0, 0), (0, 1, 0, 0)), ((0, 0, 1, 0), (0, 0, 0, 1))]
    for i, j, k in permutations(range(3)):
        dx = tuple(a-b for a, b in zip(points[i][0], points[j][0]))
        dy = tuple(a-b for a, b in zip(points[i][1], points[j][1]))
        yield dx, 4
        yield dy, 4
        yield tuple(a+b for a, b in zip(dx, dy)), 4
        mixed = tuple(x+y-u-v for x, y, u, v in zip(points[i][0], points[j][1], *points[k]))
        yield mixed, 6
        yield tuple(-a for a in mixed), 6


def cover_size(cell, forms):
    """Certify the *whole* real unit cube by one lift or the union of two."""
    singles = []
    for shift in product((0, -5), repeat=4):
        corner = [x+s for x, s in zip(cell, shift)]
        exceptional = []
        for a, rhs in forms:
            limit = rhs-sum(x*y for x, y in zip(a, corner))
            if sum(max(0, v) for v in a) > limit:
                exceptional.append((a, limit))
                if len(exceptional) > 1:
                    break
        if not exceptional:
            return 1
        if len(exceptional) == 1:
            singles.extend(exceptional)
    for (a, u), (b, v) in combinations(singles, 2):
        if sum(max(0, x+y) for x, y in zip(a, b)) <= u+v:
            return 2
    raise AssertionError(f"uncovered cell {cell}")


def ball_count(n, missing, offsets):
    """Test uncoloured oriented balls; every absent endpoint needs a visible neighbour."""
    step = (1, 0)
    adjacent = [(x-y, x+2*y) for x, y in offsets]
    ends = [(a-step[0], b-step[1]) for a, b in adjacent]
    r = 1+2*max(max(abs(x), abs(y), abs(x+y)) for x, y in offsets)

    def bits(radius, positions):
        indices = {v: j for j, v in enumerate(product(range(-radius, radius+1), repeat=2))}
        return sum(1 << indices[v] for v in set(positions))

    expected, absent = bits(r-1, adjacent), bits(r, ends)
    return sum(inner & expected == expected and not outer & absent
               for inner, outer in zip(graph_words(n, missing, r-1), graph_words(n, missing, r), strict=True))


def placements(lanes, middle, *, turns=None):
    """Translate the same operation by integer multiples of the two background periods."""
    t = lanes.n//(5*lanes.m) if lanes.rise != 1 else lanes.n//(3*lanes.m)-1
    if turns is not None:
        t = turns
    dx, dy = lanes.g
    for i, phase in enumerate((0, middle, 10)):
        yield i*t*lanes.m+phase*dx, i*t*lanes.rise+phase*dy, phase


def cuts(w, a, b):
    return ((-3, w), (4, w), (-7, b), (8, a))


def turn_word(lanes, middle, a, b, *, turns=None):
    """For each bridge, collect all cuts along the open one-turn arc in the quotient."""
    period = lanes.m*lanes.n
    gates = [x+j*lanes.n for x, _, j in placements(lanes, middle, turns=turns)]
    starts = [(t+k*lanes.n, width) for t in gates for k, width in cuts(lanes.w, a, b)]
    return [sorted(width for s, width in starts if 0 < (s-t) % period < lanes.n) for t in gates]


def column_runs(lanes, middle, a, b, *, turns=None):
    """Construct the lifted intervals directly, with no use of the turn criterion."""
    n, m = lanes.n, lanes.m
    for x in range(n):
        closed, restored = set(), set()
        for start, _, phase in placements(lanes, middle, turns=turns):
            turn, t = divmod(x-start+lanes.half, n)
            t -= lanes.half
            j = phase-turn
            if t < lanes.half:
                restored.add(j % m)
            closed.update((j+k) % m for k, width in cuts(lanes.w, a, b) if 0 <= t < width)
        runs = {}
        for j in range(m):
            if j in closed or (j-1) % m in restored:
                continue
            low, high = lanes.band(x, j)
            if j in restored:
                high = lanes.band(x, j+1)[1]
            if not low < high:
                raise AssertionError("empty background band")
            runs[j] = low, high
        yield runs


def run_winds(lanes, columns, reach):
    """Lift a connected component of runs and detect a nonzero period on a cycle."""
    n = lanes.n
    seen = {}
    for col, runs in enumerate(columns):
        for start in runs:
            if (col, start) in seen:
                continue
            queue = [(col, start)]
            seen[col, start] = (0, 0)
            for i, j in queue:
                x, y = seen[i, j]
                lo, hi = columns[i][j]
                # Check every vertical lift close enough to meet the
                # interval; bands can cross the seam.
                for dx in range(-reach, reach+1):
                    t, h = divmod(i+dx, n)
                    for k, (u, v) in columns[h].items():
                        first, last = -((v+reach-1-lo)//n), (hi+reach-1-u)//n
                        for lift in range(first, last+1):
                            image = x+t, y+lift
                            if (h, k) not in seen:
                                seen[h, k] = image
                                queue.append((h, k))
                            elif seen[h, k] != image:
                                return True
    return False


class TripleTests(unittest.TestCase):
    def test_continuous_cover(self):
        forms = list(constraints())
        self.assertEqual(len(forms), 30)
        histogram = Counter(cover_size(c, forms) for c in product(range(5), repeat=4))
        self.assertEqual(histogram, {1: 593, 2: 32})

    def test_sharpness_and_missing_triples(self):
        def dist(x, y, n):
            return min(max(abs(i), abs(j), abs(i+j))
                       for i in (x, x-n, x+n) for j in (y, y-n, y+n))

        for n, triple, radius in [(5, [(0, 0), (1, 1), (2, 2)], 2),
                                  (9, [(0, 0), (3, 2), (1, 6)], 4)]:
            torus = list(product(range(n), repeat=2))
            self.assertEqual(min(max(dist(x-u, y-v, n) for x, y in triple) for u, v in torus), radius)

    def test_detect_triples_from_uncoloured_graph_balls(self):
        n = 5
        torus = set(product(range(n), repeat=2))
        field = {(x, y) for x, y in torus if (x*x+2*y) % 5 <= 2}
        for missing in (field, torus-field):
            for offsets in [[(-1, -1), (0, 0), (1, 1)], [(1, -2), (-1, 0), (2, 0)],
                            [(0, 0)]*3, [(0, 1), (0, 1), (1, -1)]]:
                count = sum(all(((x+i) % n, (y+j) % n) in missing for i, j in offsets)
                            for x, y in torus)
                self.assertEqual(ball_count(n, missing, offsets), count)

    def test_ordered_differences_and_obstructions(self):
        def differences(lanes, mid):
            points = [(x, y) for x, y, _ in placements(lanes, mid)]
            return Counter((x-u, y-v) for (x, y), (u, v) in permutations(points, 2))

        for n in (2017, 2020, 2039):
            lanes = Lanes(n, 20, 3)
            self.assertEqual(differences(lanes, 3), differences(lanes, 7))
            for mid in (3, 7):
                for dx, dy, j in placements(lanes, mid):
                    for x, k in product(range(-lanes.half, lanes.half), (-7, -3, 1, 4, 8)):
                        self.assertEqual(lanes.gap(x+dx, j+k), tuple(y+dy for y in lanes.gap(x, k)))
            for a, b in product(range(4), repeat=2):
                self.assertEqual(turn_word(lanes, 3, a, b), [[3], [b, 3], [a]])
                self.assertEqual(turn_word(lanes, 7, a, b), [[b], [a, 3], [3]])

    def test_intrinsic_period_from_column_runs(self):
        n = 2017
        lanes = Lanes(n, 20, 3)
        for mid in (3, 7):
            cols = list(column_runs(lanes, mid, 0, 3))
            starts = {x for x, _, _ in placements(lanes, mid)}
            long_gaps = set()
            for x, runs in enumerate(cols):
                intervals = list(runs.values())
                heights = [(u-v) % n for (_, v), (u, _) in zip(intervals, intervals[1:]+intervals[:1])]
                if 2*max(heights)*lanes.m > n:
                    long_gaps.add(x)
                if x in starts:
                    self.assertEqual(sum(2*(v-u)*lanes.m > 3*n for u, v in intervals), 1)
            self.assertEqual(long_gaps, {(x+h) % n for x in starts for h in range(lanes.w)})
            self.assertLess(2*max(long_gaps), n)

    def test_actual_runs_across_seams(self):
        lanes = Lanes(1301, 20, 2)
        for middle, a, b in ((3, 0, 2), (7, 0, 2), (3, 2, 0), (7, 2, 0), (3, 1, 2), (7, 2, 1)):
            columns = list(column_runs(lanes, middle, a, b))
            width = a if middle == 3 else b
            self.assertEqual(run_winds(lanes, columns, 1), width == 0)
            if width > 0:
                self.assertFalse(run_winds(lanes, columns, width))
            if width == 1:
                self.assertTrue(run_winds(lanes, columns, width+1))


if __name__ == "__main__":
    unittest.main()
