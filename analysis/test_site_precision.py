"""Small exact controls for the two finite-size estimates and the quotient probes."""
import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

from site_exit_replay import neighbours
from site_hexagon_budget import size_check
from site_hexagon_budget import verify as verify_size
from site_precision_summary import intersection
from site_quotient_gap import WIDTHS, check_size, collision_bound
from site_quotient_gap import verify as verify_gap
from site_quotient_window import header, log_lower, power_lower, prove, window


def norm(x, y):
    return max(abs(x), abs(y), abs(x+y))


def hexagon(family, r, orbit):
    root = orbit, 0, 0

    def interior(v):
        i, x, y = v
        if family == "T":
            return norm(3*x+y, y) < 3*r
        if i == orbit:
            return norm(x, y) < r
        return any(norm(a, b) < r for _, a, b in neighbours(family, v))

    queue, inside, outside = [root], {root}, set()
    for u in queue:
        for v in neighbours(family, u)-inside:
            if interior(v):
                inside.add(v)
                queue.append(v)
            else:
                outside.add(v)
    return inside, outside


def subsets(sites):
    for k in range(len(sites)+1):
        yield from map(set, combinations(sites, k))


def reachable(family, opened, root):
    result = set()
    stack = [root]
    while stack:
        v = stack.pop()
        if v in opened and v not in result:
            result.add(v)
            stack.extend(neighbours(family, v))
    return result


class PrecisionTests(unittest.TestCase):
    def test_only_the_plane_endpoint_is_used(self):
        upper = {"method": "site-outer-hexagon-v1", "verified": True, "p_star": {},
                 "a_star": {"lower": "3.665627303583", "upper": "4.508193229490",
                            "upper_exact": "1/log(6241723/5000000)"}}
        lower = {"method": "site-quotient-window-v1", "verified": True,
                 "plane_upper_bound": False, "plane_a_star_gt": "3.665644514600",
                 "quotient_optimum_lt": "3.668853"}
        result = intersection(upper, lower)
        self.assertEqual(result["a_star"]["width"], "0.842548714890")
        self.assertEqual(result["a_star"]["upper"], upper["a_star"]["upper"])
        with self.assertRaises(ValueError):
            intersection(upper, dict(lower, plane_upper_bound=True))
        with self.assertRaises(ValueError):
            intersection(dict(upper, verified=False), lower)

    def test_two_shells_and_h_orbits(self):
        for r in range(1, 18):
            for orbit in (0, 1):
                inner, outer = hexagon("H", r, orbit)
                self.assertLessEqual(len(inner), 6*r*r+2)
                self.assertEqual(len(outer), 6*r)
                self.assertTrue(all(i == orbit and norm(x, y) == r for i, x, y in outer))
            inner, outer = hexagon("T", r, 0)
            self.assertEqual(len(inner), 9*r*r-3*r+1)
            edges = Counter((norm(3*x+y, y), y) for _, x, y in outer)
            self.assertEqual(Counter(norm(3*x+y, y) for _, x, y in outer), {3*r: 6*r, 3*r+1: 6*r})
            for (k, y), count in edges.items():
                self.assertLessEqual(count, r+1 if abs(y) == k else 2)

    def test_one_charge_per_exterior_vertex(self):
        for family, orbit in (("H", 0), ("H", 1), ("T", 0)):
            root = orbit, 0, 0
            inner, outer = hexagon(family, 1, orbit)
            p = F(2, 5)
            reached = Counter()
            for opened in subsets(inner):
                prob = p**len(opened)*(1-p)**(len(inner)-len(opened))
                cluster = reachable(family, opened, root)
                for z in outer:
                    if neighbours(family, z) & cluster:
                        reached[z] += prob
            for z in outer:
                prob = sum(p**len(s)*(1-p)**(len(inner)+1-len(s)) for s in subsets(inner | {z})
                           if z in reachable(family, s, root))
                self.assertEqual(prob, p*reached[z])
                if family == "H":
                    self.assertEqual(reached[z], p**2)

    def test_collision_plateau_both_winding_signs(self):
        # Multiply all coordinates by six. T rows are offset by y/3.
        for scale, w, y, i in product((1, 3), (2, 3, 7), range(-31, 32), range(-20, 21)):
            h = 6*y//scale
            x = 6*i+(h if scale == 3 else 0)
            for k in (-2, -1, 1, 2):
                s = 6*k*w
                cost = norm(x, h)+norm(x+s, h)-h
                least = abs(h)-h+max(abs(h), abs(s))
                half = abs(abs(s)-abs(h))//2
                distance = max(0, abs(x+(s+h)//2)-half)
                self.assertGreaterEqual(cost, least+distance)
                if not distance:
                    self.assertEqual(cost, least)

    def test_splitting_simple_projected_witnesses(self):
        # Union probabilities with three pairs of copies, starting with one
        # variable per pair. No witness may require both copies of any variable.
        witnesses = [((0, 0), (1, 0)), ((0, 1), (2, 0)), ((1, 1), (2, 1))]
        p = F(3, 7)

        def probability(terms, split):
            target = [{(v, j if v < split else 0) for v, j in term} for term in terms]
            bits = set.union(*target)
            return sum(p**len(s)*(1-p)**(len(bits)-len(s)) for s in subsets(bits)
                       if any(t <= s for t in target))

        for terms in subsets(witnesses):
            if terms:
                values = [probability(terms, n) for n in range(4)]
                self.assertEqual(values, sorted(values))
        bad = [((0, 0), (0, 1))]
        self.assertGreater(probability(bad, 0), probability(bad, 1))

    def test_discovery_with_closed_and_open_first_copies(self):
        # Unwrap finite two-column cylinders. Count a collision only if it
        # touches a reached vertex and its other representative was tested.
        for family, n, orbits in (("T", 4, 1), ("H", 2, 2)):
            projected = set(product(range(orbits), range(2), range(n)))
            root = 0, 0, 0
            cases = set()
            for opened in subsets(projected):
                if root not in opened:
                    continue
                parent = {root: None}
                copies = {root: root}
                queue = [root]
                for u in queue:
                    for v in sorted(neighbours(family, u)):
                        i, x, y = v
                        key = i, x % 2, y
                        if key not in projected:
                            continue
                        if key in copies:
                            first = copies[key]
                            if v != first:
                                cases.add((key in opened, first == root))
                                self.assertNotIn(v, parent)
                                self.assertEqual((first[1]-x) % 2, 0)
                                self.assertNotEqual(first[1], x)
                                self.assertIn(parent[first], queue)
                                paths = []
                                for end in (u, parent[first]):
                                    path = []
                                    while end is not None:
                                        path.append(end)
                                        end = parent[end]
                                    paths.append(path)
                                common = set(paths[0]) & set(paths[1])
                                fork = next(z for z in paths[0] if z in common)
                                self.assertEqual(common, set(paths[1][paths[1].index(fork):]))
                                self.assertEqual(common, set(paths[0][paths[0].index(fork):]))
                            continue
                        copies[key] = v
                        parent[v] = u
                        if key in opened:
                            queue.append(v)
            # All neighbours were tested at the root; their reverse edges
            # lead to the root itself, since there are no parallel edges.
            self.assertEqual(cases, {(False, False), (True, False)})

    def test_finite_size_margins(self):
        self.assertEqual(size_check()["a_width_lt"], "954288/9554125")
        self.assertEqual(check_size(WIDTHS)["a_star_minus_a_cylinder_lt"], "79524/798875")
        for f, w in WIDTHS.items():
            self.assertGreater(collision_bound(f, w-1), 1)
            self.assertLess(collision_bound(f, w), F(94, 100))
        with self.assertRaises(ValueError):
            check_size({"H": 100, "T": 102})
        with self.assertRaises(ValueError):
            size_check(1699)
        with self.assertRaises(ValueError):
            check_size(WIDTHS, F(1, 100))

    def test_parent_and_header_rejection(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)/"invalid.json"
            p.write_text('{"verified": true}', encoding="utf-8")
            for check in (verify_gap, verify_size, header):
                with self.assertRaises(ValueError):
                    check(p)

    def test_directed_comparisons(self):
        for q in (F(4, 5), F(11, 10), F(3, 2)):
            self.assertLess(log_lower(q)+log_lower(1/q), 0)
            self.assertLessEqual(power_lower(q, F(3, 2))**2, q**3)
        prove(F(2), F(1, 2), F(1, 2), F(1, 4))
        with self.assertRaises(ValueError):
            prove(F(2), F(1, 2), F(1, 2), F(1, 2))
        with self.assertRaises(ValueError):
            power_lower(F(4), F(1, 3))

    def test_quotient_window_and_wrong_t_units(self):
        probes = [("2957/5000", "85e6ed64e6c3d", "85e6ed6c994ef"),
                  ("1183/2000", "8606a4e2dfa21", "8606a4e9f4383"),
                  ("409/1000", "d3ab6827dad15", "d3ab682eac1e1"),
                  ("83/200", "d6f68fb04ee49", "d6f68fb78fe71"),
                  ("2043/5000", "d3722be298a4a", "d3722beb267b6")]
        primitive = {F(p): tuple(F(float.fromhex(f"0x1.{value}p-1")) for value in ends)
                     for p, *ends in probes}
        records = {p: tuple(x**(3 if p < F(1, 2) else 1) for x in ends)
                   for p, ends in primitive.items()}
        self.assertEqual(window(records)["plane_a_star_gt"], "3.665644514600")
        with self.assertRaises(ValueError):
            window(primitive)
        with self.assertRaises(ValueError):
            window({**records, F("0.5914"): (F(1, 2), F(3, 4))})


if __name__ == "__main__":
    unittest.main()
