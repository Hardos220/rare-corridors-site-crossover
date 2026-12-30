"""Exact small-period controls for the winding lanes in Section 10.7."""
import unittest
from collections import Counter
from itertools import product

from test_corridor_stairs import graph_words, pair_count


class Lanes:
    def __init__(self, n, m, w, *, horizontal=False):
        d, r = divmod(n, m)
        assert m > 2*w and d > 3*m+w
        self.n, self.m, self.w = n, m, w
        self.rise = 1 if horizontal else m+1
        self.g = -r, d if horizontal else d-r
        self.b, self.half = m//2-r, (n+8*m-1)//(8*m)

    def gap(self, x, j):
        i, u = divmod(x+j*self.n, self.m)
        top = self.rise*i-(0 if self.rise == 1 else j*self.n)
        return top-self.w-self.rise*(u < self.w), top

    def band(self, x, j):
        return self.gap(x, j)[1], self.gap(x, j+1)[0]

    def phase(self, j):
        return self.b+j*self.g[0]

    def segment(self, x, ends):
        return {(x % self.n, y % self.n) for y in range(*ends)}

    def background(self):
        return set().union(*(self.segment(x, self.gap(x, j))
                             for x, j in product(range(self.n), range(self.m))))

    def bridge(self, k):
        return set().union(*(self.segment(x, self.gap(x, k+1))
                             for x in range(self.phase(k)-self.half, self.phase(k)+self.half)))

    def cut(self, j):
        start = self.phase(j)+self.n//3
        return {(x % self.n, y % self.n) for x in range(start, start+min(j, self.w))
                for y in range(*self.band(x, j))}

    def cuts(self):
        return set().union(*(self.cut(j) for j in range(self.w+2)))

    def shift(self, field, dx, dy):
        return {((x+dx) % self.n, (y+dy) % self.n) for x, y in field}


def winds(n, sites, reach):
    """Detect an unbounded component by lifting *all* edges, including period seams."""
    steps = set(product(range(-reach, reach+1), repeat=2))-{(0, 0)}
    lifts = {}
    for start in sites:
        if start in lifts:
            continue
        lifts[start] = start
        queue = [start]
        for v in queue:
            a, b = lifts[v]
            for dx, dy in steps:
                x, y = a+dx, b+dy
                u = x % n, y % n
                if u not in sites:
                    continue
                if u not in lifts:
                    lifts[u] = x, y
                    queue.append(u)
                elif lifts[u] != (x, y):
                    return True
    return False


def visible_pairs(n, missing, margin):
    """Zero-colour positions of the short diagonal word, evaluated without BFS."""
    c = n//3
    return sum(((x+c) % n, (y+c) % n) in missing
               and all(((x+i) % n, (y+i) % n) not in missing for i in range(margin, c-margin+1))
               for x, y in missing)


class WindingTests(unittest.TestCase):
    cases = ((101, 4, 1), (239, 6, 2), (246, 6, 2), (269, 7, 3))

    def test_translation_and_period_seams(self):
        for n, m, w in self.cases:
            a = Lanes(n, m, w)
            dx, dy = a.g
            base = a.background()
            self.assertEqual(a.shift(base, dx, dy), base)
            for x, j in product(range(-n, n), range(-1, m+1)):
                low, high = a.gap(x, j)
                self.assertEqual(a.gap(x+n, j-m-1), (low, high))
                self.assertEqual(a.gap(x, j+m), (low+n, high+n))
                self.assertEqual(a.gap(x+dx, j+1), (low+dy, high+dy))
                self.assertLessEqual(low, min(a.gap(x+h, j)[1] for h in range(1-w, w))-w)
            for k in range(w+1):
                self.assertEqual(a.bridge(k), a.shift(a.bridge(0), k*dx, k*dy))
                self.assertTrue(a.bridge(k) <= base)
                self.assertFalse(base & a.cuts())
                self.assertEqual(set(range(w)), {u for u in range(w)
                                 if a.gap(a.phase(k)+u, k+1)[1]-a.gap(a.phase(k)+u, k+1)[0] == w})

    def test_full_period_from_centre_pattern(self):
        for n, m, w in self.cases:
            a = Lanes(n, m, w)
            for k in range(w+1):
                field = (a.background() | a.cuts())-a.bridge(k)
                counts = Counter(x for x, _ in field)
                self.assertFalse(any(all(counts[x] == counts[(x+t) % n] for x in range(n)) for t in range(1, n)))
                column = {y for x, y in field if x == a.phase(k) % n}
                self.assertFalse(any({(y+t) % n for y in column} == column for t in range(1, n)))

    def test_diagonal_pair_counts(self):
        for n, m, w in self.cases:
            a = Lanes(n, m, w)
            full = set(product(range(n), repeat=2))
            base = a.background() | a.cuts()
            ref = base-a.bridge(0)
            for k in range(w+1):
                field = base-a.bridge(k)
                self.assertEqual(len(a.shift(a.bridge(k), n//3, n//3) & a.cuts()), k*w)
                self.assertFalse(a.shift(a.bridge(k), -(n//3), -(n//3)) & a.cuts())
                self.assertEqual(pair_count(n, field), pair_count(n, ref)-k*w)
                self.assertEqual(pair_count(n, full-field), pair_count(n, full-ref)-k*w)

    def test_shorter_word_requires_room_for_the_diagonal(self):
        # At N=269 the diagonal can still meet a stair after the first
        # ceil(D) positions. The long word above works but the short one fails.
        a = Lanes(269, 7, 3)
        base = a.background() | a.cuts()
        self.assertEqual(visible_pairs(269, base-a.bridge(0), 39), visible_pairs(269, base-a.bridge(1), 39))
        for n, m, w in ((1009, 7, 3), (1307, 8, 2)):
            a = Lanes(n, m, w)
            d, c = (n+m-1)//m, n//3
            self.assertLess(2*d, c)
            self.assertGreater(d, m*(2*(m+1)+w))
            base = a.background() | a.cuts()
            count = visible_pairs(n, base-a.bridge(0), d)
            for k in range(1, w+1):
                self.assertEqual(visible_pairs(n, base-a.bridge(k), d), count-k*w)

    def test_second_large_cut_blocks_the_bypass(self):
        for n, m, w in self.cases:
            a = Lanes(n, m, w)
            base = set(product(range(n), repeat=2))-a.background()
            for k in range(w+1):
                opened = (base | a.bridge(k))-a.cut(k)
                self.assertTrue(winds(n, opened, max(k, 1)))
                self.assertEqual(winds(n, opened-a.cut(w+1), max(k, 1)), k == 0)

    def test_oriented_histograms_on_a_prime_period(self):
        n = 43
        a = Lanes(n, 3, 1)
        full = set(product(range(n), repeat=2))
        base = a.background() | a.cuts()
        left, right = (base-a.bridge(k) for k in (0, 1))
        for x, y in ((left, right), (full-left, full-right)):
            self.assertEqual(Counter(graph_words(n, x, 3)), Counter(graph_words(n, y, 3)))


if __name__ == "__main__":
    unittest.main()
