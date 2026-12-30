"""Exhaustive finite controls for the visible contact comparison."""
from fractions import Fraction as Q
from itertools import product
import unittest

import site_endpoint_bounds as endpoints
import site_rim_bound as rim
from site_rim_certificate import reflected_bounds
import site_rim_crosscheck as check


class RimTests(unittest.TestCase):
    def test_caps_on_hexagon_with_reflection(self):
        root = (0, 0, 0)
        vertices = [root, (1, 0, 0), (0, 0, 1), (1, -1, 1), (0, -1, 1), (1, -1, 0)]
        adj = {v: check.base.neighbours("H", v) & set(vertices) for v in vertices}
        self.assertTrue(all(len(neighbours) == 2 for neighbours in adj.values()))
        p = Q(3, 5)
        parents = vertices[2:5]
        exact = [Q()]*3
        for state in range(1 << len(vertices)):
            opened = {v for j, v in enumerate(vertices) if state >> j & 1}
            reached = opened & {root}
            for _ in vertices:
                reached |= opened & set().union(*(adj[v] for v in reached))
            for j, v in enumerate(parents):
                if v in reached:
                    exact[j] += p**len(opened)*(1-p)**(len(vertices)-len(opened))
        weights, lower = [Q(2), Q(3), Q(1)], [v/3 for v in exact]
        raw = sum(x*y for x, y in zip(weights, exact, strict=True))
        limits = list(endpoints.reach_caps(adj, root, parents, lower, weights, p, raw))
        self.assertEqual(limits[0], limits[2])
        self.assertTrue(all(v*endpoints.GRID <= cap for v, cap in zip(exact, limits, strict=True)))
        fixed = list(zip(weights, lower, strict=True))
        check.check_reach_caps(set(vertices), root, parents, fixed, raw, p, limits)
        with self.assertRaises(AssertionError):
            check.check_reach_caps(set(vertices), root, parents, fixed, raw, p,
                                   [int(lower[0]*endpoints.GRID)+1, *limits[1:]])

    def test_separate_signed_envelopes(self):
        groups = [{4: ("1:2", 3, (2, 3, 4, 5, 6))}]*2
        rates = {"1:2": None}
        self.assertEqual(rim.envelopes(rates, groups, False), {"1:2": "1:2"})
        self.assertEqual(rim.envelopes(rates, groups, True),
                         {"1:2:0:4": "1:2", "1:2:1:4": "1:2"})
        constraints = [((2, 0, 3, 1, 0), 7), ((0, 3, 5, 0, 1), 9)]
        coeff = [-2, 0, 0, 1, -1]
        coeff[2] = rim._shortfall(constraints, coeff)
        self.assertEqual(coeff[2], 4)
        independent = [(v, c*10**10) for v, c in constraints]
        check.verify_envelope(independent, coeff)
        coeff[2] -= 1
        with self.assertRaises(AssertionError):
            check.verify_envelope(independent, coeff)

    def test_two_neighbour_reach(self):
        # The centre has both its remaining neighbours on the displayed path.
        # Wire any nonempty subset of the other vertices to the source.
        for a, b in product(range(1, 4), repeat=2):
            n = 1+a+b
            path = [((1 << (j+1)) | (1 << j)) for j in range(n-1)]
            for s in (Q(1, 4), Q(3, 5), Q(5, 6)):
                form = rim.reach_form(("neighbours", a, 0, n-1, a, b), s)
                terms = []
                for state in range(1 << n):
                    prob = s**state.bit_count()*(1-s)**(n-state.bit_count())
                    terms.append([(1 << j, c*prob) for j, c in form])
                for source in range(1, 1 << n):
                    if source >> a & 1:
                        continue
                    score = Q()
                    for state, row in enumerate(terms):
                        reached = state & source
                        while True:
                            before = reached
                            for edge in path:
                                if edge & reached:
                                    reached |= state & edge
                            if reached == before:
                                break
                        score += sum(value for bit, value in row if bit & reached)
                    self.assertGreaterEqual(score, 0)
                    if source in (1, 1 << (n-1)) and (source == 1 and a == 1 or source != 1 and b == 1):
                        self.assertEqual(score, 0)

    def test_reflection_and_neighbour_geometry(self):
        row = dict(entrance=[0, -1], root_vertex=[0, 0, 0], forbidden=[[1, 0, -1]])
        items = [dict(entrance=[0, -1], parent=[1, x, 1], site=[0, x, 2], num=v)
                 for x, v in ((-2, 7), (-1, 4), (0, 9))]
        tubes = dict(selectors=items)
        mirror = reflected_bounds({"rows": [row]}, tubes)
        self.assertEqual([t["num"] for t in mirror["selectors"]], [9, 4, 9])
        row["forbidden"] = [[1, 1, -1]]
        self.assertEqual(reflected_bounds({"rows": [row]}, tubes), tubes)
        paths = [([items[1]["parent"], [0, x, 1], items[k]["parent"]],
                  [items[1]["site"], items[k]["site"]]) for x, k in ((-1, 0), (0, 2))]
        self.assertEqual(list(rim.neighbours_of_parent({"paths": paths}, items, (0, 0, 0))),
                         [("neighbours", 1, 0, 2, 2, 2)])
        self.assertEqual(list(rim.neighbours_of_parent({"paths": paths}, items, (1, -1, 1))), [])
        paths[1][0][1] = paths[0][0][1]
        with self.assertRaises(ValueError):
            list(rim.neighbours_of_parent({"paths": paths}, items, (0, 0, 0)))

    def test_sharing_needs_the_longer_route(self):
        rim.check_cover()
        check.multiplicities()
        rim.check_cover(True)
        check.multiplicities(True)
        unit, costs = rim.payments(True)
        self.assertEqual(unit, 180)
        self.assertEqual([costs[i] for i in (13, 22, 23, 29, 31)], [45, 45, 30, 30, 25])
        for d in (1, 2):
            s = Q(149, 250)
            self.assertEqual(list(rim.exterior(d, s, True)), check.patterns(d, s, True))
        # A payment out to radius three can fail, even on an open path.
        active = {-2, 0, -4}
        paid = sum(Q(1, sum(abs(y-z) <= 2 for y in active)) for z in active if abs(z) <= 3)
        self.assertEqual(paid, Q(5, 6))

    def test_joint_masses_and_exterior_laws(self):
        for s in (Q(3, 5), Q(14933, 25000)):
            for d in (1, 2):
                self.assertEqual(rim.interior(d, s), check.profiles(d, s))
                self.assertEqual(list(rim.exterior(d, s)), check.patterns(d, s))
                resources, rows = rim.laws(d, s)
                self.assertEqual(len(resources), 35)
                self.assertTrue(all(0 <= b <= a[0]*m[2] for m, values in rows
                                    for a, b in zip(resources, values, strict=True)))

    def test_inner_faces_with_arbitrary_port_partitions(self):
        s = Q(2981, 5000)
        for kind, count in ((3, 553), (4, 2838)):
            explicit = rim.interior(kind, s)
            self.assertEqual(len(explicit), count)
            self.assertEqual(explicit, check.profiles(kind, s))
            self.assertEqual(list(rim.exterior(kind-2, s, True)), check.patterns(kind-2, s, True))
            self.assertTrue(all(w[2] == sum(w[5:]) for w in explicit))

    def test_inner_faces_require_every_site_and_exclude_root(self):
        root = (0, 0, 0)
        inside = {(o, x, y) for x in range(-18, 13) for y in range(-11, 22)
                  for o in (0, 1) if abs(2*x+y+o) <= 13}
        paths = [
            [(1, -17, 20), (0, -16, 20), (1, -16, 19), (0, -16, 19), (1, -16, 18),
             (0, -15, 18), (1, -15, 17), (0, -15, 17), (1, -15, 16)],
            [(1-j%2, -17+(j+1)//2, 21) for j in range(9)]]
        for d, path in enumerate(paths, 1):
            pos = (0, 4-d, 4, 8-d, 8)
            contacts = []
            for k in pos:
                z, = check.base.neighbours("H", path[k])-inside
                contacts.append(z)
            arcs = []
            for i in range(4):
                part, ends = path[pos[i]:pos[i+1]+1], contacts[i:i+2]
                arcs.extend([(part, ends), (part[::-1], ends[::-1])])
            plan = {"paths": arcs, "five": [[contacts[2], contacts[1], contacts[3], d, 0]]}
            rim.check_faces(inside, root, plan)
            check.check_inner_geometry(d, path, root, inside)
            extra, = (check.base.neighbours("H", path[3-d]) & inside)-set(path)
            for mask, start in ((inside-{extra}, root), (inside, extra)):
                with self.assertRaises(ValueError):
                    rim.check_faces(mask, start, plan)
                with self.assertRaises((AssertionError, ValueError)):
                    check.check_inner_geometry(d, path, start, mask)

    def test_prices_and_marginal_envelope(self):
        s = Q(3, 5)
        for d in (1, 2):
            key = f"{d}:2"
            table = [[rim.GRID, 0, 0, 0, 0] for _ in check.profiles(d, s)]
            steps = ((2, Q(1)), (0, s), (1, s), (2, s**2), (3, s**2))
            vector = [v*10 for _, v in steps]
            coeff = [0, 0, 10, 0, 0]
            rim.check_prices(d, s, table)
            check.verify_prices(d, s, vector, coeff, table)
            coeff[2] -= 1
            self.assertEqual(rim.floor_intercept(key, s, steps, table, [10]*4, coeff), 1)
            with self.assertRaises(AssertionError):
                check.verify_prices(d, s, vector, coeff, table)
            table[0][0] = 0
            with self.assertRaises(ValueError):
                rim.check_prices(d, s, table)
            with self.assertRaises(AssertionError):
                check.verify_prices(d, s, vector, coeff, table)

    def test_short_cycle_and_forbidden_route(self):
        items = [{"site": [0, j, 0], "parent": [1, j, 0]} for j in range(8)]
        arcs = [(items[j]["site"], items[(j+1) % 8]["site"]) for j in range(8)]
        paths = [[[], a] for e in arcs for a in (e, e[::-1])]
        plan = {"paths": paths, "five": []}
        root = (0, 0, -10)
        with self.assertRaisesRegex(ValueError, "short rim cycle|inadmissible continuation"):
            rim.windows(plan, items, root)
        with self.assertRaises(ValueError):
            rim.windows({"paths": paths[:2], "five": []}, items, (0, 0, 0))


if __name__ == "__main__":
    unittest.main()
