"""Checks of the two bond embeddings and forced paths of Section 9.6."""
import unittest
from itertools import pairwise, product

from strip_decay import honeycomb, triangular_dual


def neighbours(q, vertex):
    o, i, j = vertex
    sign = 2*o-1
    return {(1-o, i+sign, j), (1-o, i, j+sign*q), (1-o, i, j+sign*(q+1))}


def project(width, vertex):
    o, i, j = vertex
    return o, i % width, j


def rise(q, i, j):
    if not q:
        return [(0, i, j), (1, i, j), (0, i, j+1)]
    return [(0, i, j), (1, i-1, j), (0, i-1, j+2), (1, i-1, j+1), (0, i-1, j+3)]


def left(q, i, j):
    if not q:
        return [(0, i, j), (1, i-1, j), (0, i-1, j)]
    return [(0, i, j), (1, i-1, j), (0, i-1, j+1), (1, i-1, j-1), (0, i-1, j)]


def top(q, first, width, a):
    """Start at b1,b2 in local row P=0; include the approach from below."""
    last = first+width-1
    arms = []
    for b, end in ((first+a, first+q), (last+1-a, last+q)):
        path = rise(q, b+q, -1-2*q)
        for i in range(b, end, 1 if b < end else -1):
            step = left(q, i, 0) if b > end else left(q, i+1, 0)[::-1]
            path.extend(step[1:])
        for _ in range(1 if q else 3):
            path.extend(rise(q, *path[-1][1:])[1:])
        arms.append(path)
    if q:
        arms[1].extend([(1, last, 2), (0, last, 4)])
    arms[1].append((1, last, 3))
    return arms


class BondGapTests(unittest.TestCase):
    def check_path(self, q, path):
        for v, u in pairwise(path):
            self.assertIn(u, neighbours(q, v))
            self.assertIn(v, neighbours(q, u))

    def test_coordinates_against_both_transfers(self):
        for q, (nv, edges) in enumerate((honeycomb(), triangular_dual())):
            self.assertEqual(nv, 2)
            # Orient the transfer data out of type zero. Type one of T*
            # in the proof is based one e2 translation higher.
            actual = set()
            for u, v, i, j in edges:
                self.assertEqual(u+v, 1)
                if u:
                    i, j = -i, -j
                actual.add((1, i, j-q))
            self.assertEqual(actual, neighbours(q, (0, 0, 0)))
            self.assertEqual(len(edges), len(actual))

    def test_entrance_and_ascending_paths(self):
        for q in (0, 1):
            r, d = 1+2*q, q+1
            entrance = [(0, 0, 1)]
            if q:
                entrance.extend([(1, -1, 1), (0, -1, 3)])
            for j in range(1-d, 1):
                self.check_path(q, [(1, 0, j), *entrance])
            for _ in range(5):
                entrance.extend(rise(q, *entrance[-1][1:])[1:])
            self.assertEqual(entrance[-1], (0, -6*q, 6*r))
            self.assertTrue(all(j > 0 for _, _, j in entrance))
            self.check_path(q, entrance)
            self.check_path(q, left(q, 0, 0))
            unit = rise(q, 0, 0)
            self.assertEqual(unit[-1], (0, -q, r))
            # Heights multiplied by 3, including the physical type-one offset.
            self.assertTrue(all(3*j//r+o > 0 for o, _, j in unit[1:]))

    def test_seam_edges_and_fresh_continuations(self):
        for q, width, first in product((0, 1), range(29, 36), (-7, 0, 19)):
            last, d = first+width-1, 1+q
            arms = top(q, first, width, 6)
            reached = set().union(*arms)
            self.assertEqual(len({project(width, v) for v in reached}), len(reached))
            self.assertTrue(set(arms[0]).isdisjoint(arms[1]))
            self.assertEqual(max(j for _, _, j in reached), 3+q)
            self.assertEqual([i for o, i, j in reached if j == 3+q and o == 1-q], [last])
            for side, path in enumerate(arms):
                self.check_path(q, path)
                self.assertEqual(path[-1], (side, (first, last)[side], 3))
                for k in range(3):
                    self.assertTrue(any(u[2] <= k < v[2] for u, v in pairwise(path)))
            i = last+1
            choices = [[arms[0][-1], (1, first-1, 3), (0, first-1, 3+d)],
                       [arms[1][-1], (0, i, 3), (1, i, 3-q)]]
            if q:
                choices[1].extend([(0, i, 4), (1, i, 3)])
            choices[1].append((0, i, 3+d))
            seam = [frozenset(project(width, v) for v in p[:2]) for p in choices]
            self.assertEqual(seam[0], seam[1])
            self.assertNotEqual(frozenset(choices[0][:2]), frozenset(choices[1][:2]))
            for arm in arms:
                self.assertFalse(any(frozenset(project(width, v) for v in edge) == seam[0]
                                     for edge in pairwise(arm)))
            for path in choices:
                for _ in range(2):
                    path.extend(rise(q, *path[-1][1:])[1:])
                self.check_path(q, path)
                self.assertTrue(reached.isdisjoint(path[1:]))
                self.assertTrue(all(j >= 2 for _, _, j in path[1:]))
                self.assertGreater(path[-1][2], 3+q+d)

    def test_exit_to_reached_projection(self):
        # Exhaust all bond assignments on small quotients. The two orders
        # make different lift choices for some reached vertices.
        for q, width, height in ((0, 2, 2), (1, 2, 3)):
            vertices = set(product((0, 1), range(width), range(height)))
            edges = [(v, project(width, u)) for v in sorted(vertices) if v[0] == 0
                     for u in sorted(neighbours(q, v)) if project(width, u) in vertices]
            indices = {frozenset(edge): i for i, edge in enumerate(edges)}
            self.assertEqual(len(indices), len(edges))
            collisions = 0
            for mask in range(1 << len(edges)):
                root = (0, 0, 0)
                queue, seen, tested = [root], {root: root}, set()
                for v in queue:
                    for u in sorted(neighbours(q, v), reverse=bool(mask % 2)):
                        y = project(width, u)
                        if y not in vertices or y in seen:
                            continue
                        index = indices[frozenset((project(width, v), y))]
                        tested.add(frozenset((v, u)))
                        if mask >> index & 1:
                            seen[y] = u
                            queue.append(u)
                for v in queue:
                    for u in neighbours(q, v):
                        y = project(width, u)
                        if y in vertices and u != seen.get(y) and frozenset((v, u)) not in tested:
                            self.assertIn(y, seen)
                            self.assertNotEqual(u, seen[y])
                            collisions += 1
            self.assertGreater(collisions, 0)


if __name__ == "__main__":
    unittest.main()
