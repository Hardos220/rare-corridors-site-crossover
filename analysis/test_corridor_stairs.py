"""Finite controls for the two observation radii in Section 10.6.

All distances are in the infinite tiling. For distances between periodic
sets, a multi-source search on the torus gives the exact minimum over lifts.
"""
import unittest
from collections import Counter, deque
from itertools import product

from make_followup import REPS, triangular_links


def staircase(m, d, w, k=None, *, fill=False):
    """Direct retained centres with their lane and the left/right plateau."""
    h, a = 3*d, d//2
    assert m % 3 == 0 and m > w and 0 < w < min(a, d-a)
    assert k is None or 0 <= k <= w
    out = {}
    for i, j in product(range(3*m), range(m)):
        for u in range(d):
            if i == 0 and j != k and a <= u < a+w:
                continue
            width = 0 if fill and j != k else min(w, j)
            if i == m and a <= u < a+width:
                continue
            for t in range(h-w-d*(u < w)):
                x, y = i*d+u, i*d+j*h+t
                # With the other second gates filled in, the two parts of
                # the cut plateau belong to consecutive finite islands.
                split = (m if j == k else 0)*d+a
                out[x, y % (m*h)] = (j-m*(y//(m*h)), int(x >= split))
    return out


def gate_distance(m, d, w, complement):
    """Use the common graph containing every possible restored site."""
    n, a = 3*m*d, d//2
    rules = [[] for _ in REPS]
    for i, j, x, y in triangular_links():
        rules[i].append((j, x, y))
        rules[j].append((i, -x, -y))
    first = {(a+x, j*3*d+t) for j in range(w+1) for x in range(w) for t in range(3*d-w)}
    second = {((x+n//3) % n, (y+n//3) % n) for x, y in first}
    # The uniform reference keeps the ordinary width-w second cut on all
    # lanes in the complement. In the direct model open all such cuts.
    if complement:
        allowed = set(product(range(n), repeat=2)) - staircase(m, d, w).keys()
        allowed.update(second)
    else:
        allowed = set(staircase(m, d, w, fill=True)) | first
    assert first | second <= allowed
    distance = bytearray(3*n*n)
    queue = deque()
    for x, y in first:
        distance[x*n+y] = 1
        queue.append((0, x, y, 0))
    while queue:
        i, x, y, h = queue.popleft()
        if i == 0 and (x, y) in second:
            return h
        for j, dx, dy in rules[i]:
            u, v = (x+dx) % n, (y+dy) % n
            key = (j*n+u)*n+v
            if not distance[key] and (j or (u, v) in allowed):
                distance[key] = 1
                queue.append((j, u, v, h+1))
    raise AssertionError("disconnected reference")


def graph_words(n, missing, r, word=None):
    """Walk the actual graph in triangular coordinates, with uncoloured roots."""
    def present(a, b):
        return (a-b) % 3 or ((2*a+b)//3 % n, (b-a)//3 % n) not in missing

    bits = {(x, y): 1 << j for j, (x, y) in enumerate(
        product(range(-r, r+1), repeat=2))}
    for i, j, (u, v) in product(range(n), range(n), REPS):
        a, b = i-j+u, i+2*j+v
        if not present(a, b):
            continue
        seen = {(0, 0)}
        frontier = seen
        for _ in range(r):
            after = set()
            for x, y in frontier:
                for dx, dy in ((0, 1), (1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1)):
                    z = x+dx, y+dy
                    if z not in seen and present(a+z[0], b+z[1]):
                        after.add(z)
            seen.update(after)
            frontier = after
        if word is None:
            yield sum(bits[z] for z in seen)
        else:
            yield word[0] not in seen and word[-1] not in seen and set(word[1:-1]) <= seen


def pair_count(n, missing):
    c = n//3
    return sum(((x+c) % n, (y+c) % n) in missing for x, y in missing)


class StaircaseTests(unittest.TestCase):
    def test_visible_diagonal_pair(self):
        for c in (1, 2, 3):
            n = 3*c
            e, f, g = (1, 0), (0, 1), (-1, 1)
            path = [(0, 0)]
            for dx, dy in [f]+[f, e]*(c-1)+[f, g]*c+[e]:
                x, y = path[-1]
                path.append((x+dx, y+dy))
            self.assertEqual(path[-1], (0, 3*c))
            self.assertTrue(all((x-y) % 3 for x, y in path[1:-1]))
            word = [(x-path[2*c][0], y-path[2*c][1]) for x, y in path]
            field = {(i, j) for i, j in product(range(n), repeat=2) if (i*i+j) % 5 <= 2}
            for missing in (field, set(product(range(n), repeat=2))-field):
                self.assertEqual(sum(graph_words(n, missing, 2*c, word)), pair_count(n, missing))

    def test_exact_oriented_histograms(self):
        m, d, w = 3, 4, 1
        n = 3*m*d
        plane = set(product(range(n), repeat=2))
        a, b = (set(staircase(m, d, w, k)) for k in (0, 1))
        self.assertNotEqual(a, b)
        for inverted, left, right in ((False, plane-a, plane-b), (True, a, b)):
            r = (gate_distance(m, d, w, inverted)-1)//2
            self.assertGreaterEqual(r, 3)
            self.assertEqual(Counter(graph_words(n, left, r)), Counter(graph_words(n, right, r)))

    def test_distant_gates_in_honeycomb_metric(self):
        m, d, w = 18, 6, 1
        n = 3*m*d
        direct, inverted = [gate_distance(m, d, w, c) for c in (False, True)]
        self.assertLessEqual(direct, n)
        self.assertGreater(inverted, n+1)
        self.assertLessEqual(inverted, 4*n//3)

    def test_periods_and_diagonal_counts(self):
        for m, d, w in ((6, 6, 2), (9, 8, 3)):
            n = 3*m*d
            plane = set(product(range(n), repeat=2))
            original = set(staircase(m, d, w))
            baseline = pair_count(n, plane-original)
            for k in range(w+1):
                kept = set(staircase(m, d, w, k))
                self.assertEqual(len(kept-original), w*(3*d-w))
                self.assertEqual(pair_count(n, plane-kept), baseline-k*(3*d-w))
                self.assertEqual(pair_count(n, kept), baseline-k*(3*d-w)-n*n+2*len(kept))
                counts = Counter(x for x, _ in kept)
                self.assertFalse(any(all(counts[x] == counts[(x+t) % n] for x in range(n))
                                     for t in range(1, n)))
                self.assertEqual({y for x, y in kept if x == d//2}, set(range(3*k*d, 3*(k+1)*d-w)))

    def test_separation_and_joins(self):
        m, d, w = 6, 6, 2
        n, a = 3*m*d, d//2
        for k in range(1, w+1):
            field = staircase(m, d, w, k)
            groups = staircase(m, d, w, k, fill=True)
            self.assertTrue(field.keys() <= groups.keys())
            for (x, y), label in groups.items():
                for dx, dy in product(range(1-k, k), repeat=2):
                    i, u = divmod(x+dx, n)
                    j, v = divmod(y+dy, n)
                    if (u, v) in groups:
                        lane, part = groups[u, v]
                        self.assertEqual(label, (lane+(j-i)*m, part+i))
            for i in range(3*m):
                # A doorway of exact width 2d-w joins the two plateaux.
                for t in range(2*d-w):
                    y = ((i+3*k)*d+t) % n
                    for x in range(i*d-1, i*d+w+1):
                        self.assertIn((x % n, y), field)
            for y in range(3*k*d, 3*(k+1)*d-w):
                self.assertIn((a, y), field)
                for u in range(w):
                    self.assertEqual((n//3+a+u, (y+n//3) % n) in field, u >= k)


if __name__ == "__main__":
    unittest.main()
