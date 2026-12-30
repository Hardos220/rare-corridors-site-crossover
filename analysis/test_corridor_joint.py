"""Integer certificates for triples read from two separate graph-ball histograms."""
import unittest
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product

# All subdivisions are exact, including the exceptional clipped box.
DEPTH = 6
N = 6*19*2**DEPTH
BOUND = 56*N//19
LO, HI = N//6, N//4
PERIODS = [(0, 0), (N, 0), (0, N), (-N, N), (-N, 0), (0, -N), (N, -N)]


def symmetries(point):
    x, y = point
    for _ in range(6):
        yield x, y
        yield y, x
        x, y = -y, x+y


def costs(x, y):
    return 2*max(abs(x), abs(y), abs(x+y)), max(abs(x-y), abs(2*x+y), abs(x+2*y))


def verify_junction(points, centre):
    """Check the two maxima directly, independently of the search for the centre."""
    x, y, den = centre
    if den <= 0:
        return False
    rows = [costs(a*den-x, b*den-y) for a, b in points]
    return (all(sum(first)+sum(second) <= den*BOUND for first, second in combinations(rows, 2))
            and sum(h for h, _ in rows)+max(d for _, d in rows) <= den*BOUND)


def active(x, y):
    """Value and coefficients of active linear pieces of H0 and d."""
    h = max((2*x, 2, 0), (-2*x, -2, 0), (2*y, 0, 2), (-2*y, 0, -2),
            (2*(x+y), 2, 2), (-2*(x+y), -2, -2))
    d = max((2*x+y, 2, 1), (-2*x-y, -2, -1), (x+2*y, 1, 2), (-x-2*y, -1, -2),
            (x-y, 1, -1), (y-x, -1, 1))
    return h, d


def add(u, v):
    return u[0]+v[0], u[1]+v[1], u[2]+v[2]


def propose(points):
    """Cut a violated half-plane, testing rational points only. Failure is inconclusive."""
    a, b = map(sum, zip(*points, strict=True))
    x, y, den = a, b, 3
    lines = []
    for _ in range(100):
        h, d = zip(*(active(u*den-x, v*den-y) for u, v in points), strict=True)
        _, m, n = sorted(map(add, h, d))
        value, i, j = max(add(m, n), add(add(add(*h[:2]), h[2]), max(d)))
        if value <= den*BOUND:
            return x, y, den
        if i == j == 0:
            break
        # Project the centroid onto i*x+j*y=p. Clip to the earlier half-planes.
        p = (value+i*x+j*y)//den-BOUND
        norm = i*i+j*j
        f = 3*p-i*a-j*b
        x, y, den = norm*a+i*f, norm*b+j*f, 3*norm
        for idx, (u, v, w) in enumerate(lines):
            if u*x+v*y >= w*den:
                continue
            den = i*v-j*u
            x, y = p*v-j*w, i*w-p*u
            if den < 0:
                x, y, den = -x, -y, -den
            if not den or any(r*x+s*y < t*den for r, s, t in lines[:idx]):
                return None
        lines.append((i, j, p))
    return None


@lru_cache(maxsize=50000)
def certified(a, b, c, d):
    if any(sum(costs(x, y)) > BOUND for x, y in [(a, b), (c, d), (a-c, b-d)]):
        return False
    points = [(0, 0), (a, b), (c, d)]
    centre = propose(points)
    return centre is not None and verify_junction(points, centre)


def fourths(triangle):
    a, b, c = triangle
    p, q, r = [((x+u)//2, (y+v)//2) for (x, y), (u, v) in [(b, c), (c, a), (a, b)]]
    return (a, r, q), (b, p, r), (c, q, p), (p, q, r)


def diagonal(corners):
    """One permutation, rotation and fixed lift of each displacement for the whole cell."""
    triples = [((0, 0), (a, b), (c, d)) for a, b, c, d in corners]
    for i, j, k in permutations(range(3)):
        for _ in range(6):
            if all((max(vals)-LO)//N == (min(vals)-LO)//N and (max(vals)-LO) % N <= HI-LO
                   for l, r in [(i, j), (j, k)] for dim in (0, 1)
                   for vals in [[t[r][dim]-t[l][dim] for t in triples]]):
                return True
            triples = [tuple((-y, x+y) for x, y in t) for t in triples]
    return False


def cover(first, second, depth, count):
    corners = [a+b for a, b in product(first, second)]
    for (x, y), (u, v) in product(PERIODS, repeat=2):
        if all(certified(a+x, b+y, c+u, d+v) for a, b, c, d in corners):
            count[depth] += 1
            return
    if depth >= 3 and diagonal(corners):
        count["diagonal"] += 1
        return
    if depth == DEPTH:
        raise AssertionError(f"unproved cell at scale {N}: {first}, {second}")
    for left, right in product(fourths(first), fourths(second)):
        cover(left, right, depth+1, count)


class JointTests(unittest.TestCase):
    def test_continuous_tree_bound(self):
        # If 4x+y >= 20/19 the first displacement can use the alternative lift.
        # The two endpoints of the clipping line are exact on this grid.
        limit = 20*N//19
        self.assertEqual(BOUND*19, 56*N)
        self.assertTrue(5*LO < limit < 5*HI and 4*LO+HI < limit < 4*HI+LO)
        self.assertEqual((limit-LO) % 4, 0)
        self.assertEqual((limit-HI) % 4, 0)
        clip = [(x, y) for y in (LO, HI) for x in ((limit-y)//4, HI)]
        for (x, y), u, v in product(clip, (LO, HI), (LO, HI)):
            self.assertTrue(certified(x-N, y, x+u-N, y+v))
        count = Counter()
        base = ((0, 0), (N//2, 0), (N//3, N//3))
        for other in zip(*(symmetries(z) for z in base), strict=True):
            cover(base, other, 0, count)
        self.assertEqual(count, {0: 3, 1: 51, 2: 1293, 3: 2895, 4: 3378, 5: 2700, 6: 576, "diagonal": 126})

    def test_limitation_of_tree_condition(self):
        x = 4*N//19
        self.assertEqual(sum(costs(2*x, 2*x)), BOUND)
        # The other shifts beyond this list have |x| or |y| at least 2N-4N/19.
        shifts = set(product((-N, 0, N), repeat=2))-{(0, 0)}
        self.assertEqual(min(sum(costs(x+a, x+b)) for a, b in shifts), BOUND)

    def test_different_diameter_pairs(self):
        # Each deletion is bypassed in one of two observations. Test the case where
        # the index omitted from the longest pair changes after complementation.
        seen = set()
        choices = [(i, j) for i in range(1, 5) for j in range(i+1)]
        for triple in product(choices, repeat=3):
            hd = [costs(*point) for point in triple]
            totals = [h+d for h, d in hd]
            first = sum(totals)-min(totals)
            second = sum(h for h, _ in hd)+max(d for _, d in hd)
            for visits in product(*(range(h-d+1) for h, d in hd)):
                left = [d+k for (_, d), k in zip(hd, visits, strict=True)]
                right = [h-k for (h, _), k in zip(hd, visits, strict=True)]
                different = left.index(min(left)) != right.index(min(right))
                seen.add(different)
                self.assertLessEqual(sum(left)-min(left)+sum(right)-min(right),
                                     second if different else first)
        self.assertEqual(seen, {False, True})


if __name__ == "__main__":
    unittest.main()
