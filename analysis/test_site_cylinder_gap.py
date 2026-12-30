"""Finite geometry checks for the cylinder comparisons in Sections 9.1, 9.4 and 9.5."""
import unittest
from fractions import Fraction as F
from itertools import pairwise, product

from site_exit_replay import neighbours
from site_quotient_unordered import WIDTHS, check_size, unordered


def project(v, width):
    o, i, j = v
    return o, i % width, j


def axes(family, i, j):
    """Macroscopic coordinates multiplied by three, including the T shear."""
    return (3*i, 3*j) if family == "H" else (3*i+j, j)


def norm(x, h):
    return max(abs(x), abs(h), abs(x+h))


def bounds(family, width, j):
    m = width//3
    low = -2*m if family == "H" else -2*m-min(j, 3*m)//3
    return low, low+width-1


def flood(family, region, start):
    seen = {start}
    queue = [start]
    for u in queue:
        for v in neighbours(family, u) & region:
            if v not in seen:
                queue.append(v)
                seen.add(v)
    return seen


def fork(f, width, margin, a, x3, h3):
    """Lift both rectangles filled, and only the prescribed connectors outside.

    x3 and h3 are three times the displacement of the left connection.
    Independent of the exploration order or the percolation probabilities.
    """
    r = 1 if f == "H" else 3
    stem = set()
    arms = [set(), set()]

    def rise(region, i, j, units):
        for _ in range(units):
            if f == "H":
                region.update([(0, i, j), (1, i, j), (0, i, j+1)])
            else:
                region.update([(0, i, j), (0, i-1, j+1), (0, i-1, j+2), (0, i-1, j+3)])
                i -= 1
            j += r
        return i, j

    def across(region, i, j, steps):
        direction = 1 if steps > 0 else -1
        region.add((0, i, j))
        for _ in range(abs(steps)):
            if f == "T":
                region.add((0, max(i, i+direction), j-1))
            else:
                region.add((1, min(i, i+direction), j))
            i += direction
            region.add((0, i, j))
        return i, j

    stem.add((0, 0, 1))
    centre = rise(stem, 0 if f == "H" else -1, r, 5)
    for side, sign in enumerate((-1, 1)):
        region = arms[side]
        base = across(region, *centre, sign*a)
        _, j0 = rise(region, *base, margin+4)
        x0 = 3*sign*a
        x1 = x0+x3+side*3*(width-4*a)
        j1 = j0+h3*r//3
        lo, hi = sorted((x0, x1))
        for j in range(j0-r*margin, j1+r*margin+1):
            shear = j if f == "T" else 0
            row = range(-((shear-lo)//3)-margin, (hi-shear)//3+margin+1)
            region.update((o, i, j) for i in row for o in range(1+(f == "H")))
        i1 = (x1-(j1 if f == "T" else 0))//3
        top = rise(region, i1, j1, margin+5)
        i, j = across(region, *top, sign*(a-1))
        last = j+3
        if f == "H":
            for t in range(j, last):
                region.update([(0, i, t), (1, i, t)])
            region.update([(0, i, last), (1, i-1+side, last)])
        else:
            region.update((0, i, t) for t in range(j, last))
            region.add((0, i-1+side, last))
    return stem, arms, last


class CylinderGapTests(unittest.TestCase):
    def test_positive_winding_sums(self):
        result = check_size(WIDTHS)
        self.assertEqual(result["a_star_minus_a_cylinder_lt"], "1986921257/19990717500")
        for f, w in WIDTHS.items():
            self.assertLess(unordered(f, w), F(991, 1000))
            self.assertGreater(unordered(f, w-1), 1)
        for invalid in ({"H": 91, "T": 93}, {"H": 92, "T": 92}, {"H": 92}):
            with self.assertRaises(ValueError):
                check_size(invalid)

    def test_one_unordered_label_per_collision(self):
        # For each projected fork and unordered relative pair at most one
        # untested site can be charged, even when the first copy is closed.
        for f, w, n in (("H", 2, 3), ("T", 2, 5)):
            sites = list(product(range(1+(f == "H")), range(w), range(n)))
            root = sites[0]
            signs = set()
            for mask in range(1, 1 << len(sites), 2):
                opened = {v for k, v in enumerate(sites) if mask >> k & 1}
                tested, queue = {root: root}, [root]
                parent = {root: None}
                labels = {}
                for u in queue:
                    for v in sorted(neighbours(f, u)):
                        key = project(v, w)
                        if not 0 <= v[2] < n:
                            continue
                        if key not in tested:
                            tested[key] = v
                            parent[v] = u
                            if key in opened:
                                queue.append(v)
                            continue
                        first = tested[key]
                        if first == v:
                            continue
                        ancestors = set()
                        b = u
                        while b is not None:
                            ancestors.add(b)
                            b = parent[b]
                        b = parent[first]
                        while b not in ancestors:
                            b = parent[b]
                        i, j = sorted((v[1], first[1]))
                        label = project(b, w), v[0], i-b[1], v[2]-b[2], (j-i)//w
                        self.assertEqual(labels.setdefault(label, v), v)
                        signs.add(v[1] < first[1])
                self.assertTrue(set(labels.values()).isdisjoint(tested.values()))
            self.assertEqual(signs, {False, True})

    def test_sealed_fork_and_top_seam(self):
        # Small margins already separate all the arms. Check non-integral
        # terminal heights on T and all residues of the circumference.
        for f, width in product(("H", "T"), range(67, 70)):
            r, d = (1, 1) if f == "H" else (3, 2)
            for residue in range(r):
                stem, arms, last = fork(f, width, 2, 10, -54+residue, 27+residue)
                region = stem.union(*arms)
                lifted = {project(v, width): v for v in region}
                self.assertEqual(len(lifted), len(region))
                self.assertEqual(flood(f, region, (0, 0, 1)), region)
                self.assertEqual({i for _, i, j in region if j <= d}, {0})
                tips = sorted(i for o, i, j in region if j == last and o == int(f == "H"))
                self.assertEqual(tips, [tips[0], tips[0]+width-1])
                self.assertEqual(max(v[2] for v in region), last)
                for v in region:
                    for u in neighbours(f, v):
                        self.assertEqual(lifted.get(project(u, width), u), u)
                for j in range(12*r, last):
                    cols = [{i % width for _, i, t in arm if j < t <= j+d} for arm in arms]
                    self.assertTrue(all(cols) and cols[0].isdisjoint(cols[1]))
                self.assertFalse(any(u in arms[1] for v in arms[0] if v[2] > 8*r
                                     for u in neighbours(f, v)))

    def test_normal_reflections_and_rectangle_penalty(self):
        for f, i, j in product(("H", "T"), range(-16, 17), range(-12, 13)):
            x, h = axes(f, i, j)
            for dx, dh, height in ((-2, 1, -x), (1, 1, x+h)):
                mirror = height*dx-x, height*dh-h
                self.assertEqual(norm(*mirror), norm(x, h))
                self.assertEqual((mirror[0]-mirror[1]) % 3, 0)
                for t in (1, 2, 4):
                    a, b = 3*t*dx, 3*t*dh
                    excess = norm(x, h)+norm(a-x, b-h)-6*t
                    self.assertGreaterEqual(excess, max(0, min(0, a)-x, x-max(0, a), -h, h-b))

    def test_injective_core_and_last_columns(self):
        for f, r in (("H", 1), ("T", 3)):
            for width, margin in product(range(15, 27), (1, 2)):
                m = width//3
                t = m-2*margin
                core = set()
                for j in range(1, r*m+1):
                    left, right = bounds(f, width, j)
                    row = [i for i in range(-2*width, 2*width)
                           if -6*m <= axes(f, i, j)[0] < 3*(width-2*m)]
                    self.assertEqual(row, list(range(left, right+1)))
                    self.assertEqual(len({i % width for i in row}), width)
                    core.update((o, i, j) for i in row for o in range(1+(f == "H")))
                for sign in (-2, 1):
                    dx = sign*t
                    for i, j in product(range(-2*width, 2*width), range(-2, r*m+3)):
                        x, h = axes(f, i, j)
                        if (min(0, dx)-margin+1)*3 <= x <= (max(0, dx)+margin-1)*3 and 3 <= h <= 3*(m-1):
                            self.assertIn((0, i, j), core)
                left, right = bounds(f, width, r*m)
                tips = {(int(f == "H"), i, r*m+margin) for i in (left, right)}
                columns = {(o, i, j) for o in range(1+(f == "H")) for i in (left, right)
                           for j in range(r*m+1, r*m+margin+1)}
                self.assertEqual(len({project(v, width) for v in core | columns}), len(core | columns))
                for start in ([(1, 0, 0)] if f == "H" else [(0, 0, -1), (0, 0, 0)]):
                    self.assertTrue(tips <= flood(f, core | columns, start))

    def test_fresh_path_for_every_first_copy(self):
        # Shift the two tips to columns 0 and W-1 at height zero. Every
        # tested site has a reached parent, hence that parent is at j<=0.
        for width, f in product(range(3, 24), ("H", "T")):
            left, right = (int(f == "H"), 0, 0), (int(f == "H"), width-1, 0)
            if f == "T":
                d = 2
                alternatives = [[right, (0, width-1, 1), (0, width-2, 3)],
                                [left, (0, -1, 1), (0, -2, 3)]]
            else:
                d = 1
                alternatives = [[left, (0, 0, 0), (1, -1, 0), (0, -1, 1), (1, -1, 1), (0, -1, 2)],
                                [right, (0, width, 0), (1, width, 0), (0, width, 1),
                                 (1, width, 1), (0, width, 2)]]
            a, b = (route[1] for route in alternatives)
            self.assertNotEqual(a, b)
            self.assertEqual(project(a, width), project(b, width))
            for first in (a, b, None):
                route = next(path for path in alternatives if path[1] != first)
                for u, v in pairwise(route):
                    self.assertIn(v, neighbours(f, u))
                self.assertGreater(route[-1][2], d)
                if f == "H":
                    # The opposite tip was already tested, one period away.
                    other = right if route[0] == left else left
                    self.assertNotEqual(route[2], other)
                    self.assertEqual(project(route[2], width), project(other, width))
                    self.assertEqual({v for v in neighbours(f, route[3]) if v[2] <= 0}, {route[2]})
                    self.assertEqual({v for v in neighbours(f, route[4]) if v[2] <= 0}, set())


if __name__ == "__main__":
    unittest.main()
