"""Finite controls for unrestricted honeycomb continuations."""
import unittest
from fractions import Fraction as Q
from itertools import product

import site_inner_strip as strip
import site_outer_bound as outer
import site_outer_crosscheck as check
import site_triangle_check as triangle_check
import site_triangle_ring as triangle
from site_exit_bridges import bridge_plan, chain_discounts
from site_exit_tubes import selectors
from site_induced_exit import CLUSTER_RULE, entrance_types, row_graph
from site_parent_relations import ParentRow
from site_rim_certificate import fit, largest


class OuterTests(unittest.TestCase):
    def test_triangle_paths_and_bypass_event(self):
        cell, types = entrance_types("T", CLUSTER_RULE)
        root, _, graph = row_graph(cell, types, (0, -2), 9, -10, 15)
        entries = list(selectors("T", graph))
        plan = bridge_plan("T", cell, root, graph, entries)
        s = Q(101, 250)
        chain_discounts("T", cell, root, graph, entries, plan, s, {},
                        local_paths={}, joint=True, profiles=True)
        triangle.check_routes(plan)
        self.assertEqual(len(plan["detours"]), 67)
        items = [{"site": z, "parent": u, "closed": list(c) if c else None} for z, u, c, _ in entries]
        jumps = triangle.jumps(plan, items, s)
        self.assertEqual(len(jumps), 61)
        self.assertTrue(all(items[i]["closed"] is None and s**3 <= v <= s for i, v in jumps.items()))
        damaged = [dict(item) for item in items]
        for item in damaged:
            item["closed"] = None
        with self.assertRaisesRegex(ValueError, "second contact"):
            triangle.jumps(plan, damaged, s)
        for point, route in plan["detours"]:
            z, line = tuple(point), list(map(tuple, route))
            self.assertEqual(triangle.ring(z, line), triangle_check.route(z, line))
        with self.assertRaises(ValueError):
            triangle.check_routes(dict(plan, detours=plan["detours"][:-1]))
        self.assertEqual(triangle.discount(s), triangle_check.guaranteed(s))
        # Exhaust the seven undecided bits of the extra path, and the
        # last successor c. A paid redirection must reach every open choice.
        w, a, b, c = line
        band = triangle.ring(z, line)
        success = set()
        for bits in product((False, True), repeat=8):
            x, y, g, m, h, n, k, _ = bits
            if not ((x and y) or (x and h and n and k)
                    or (g and m and h and (y or (n and k)))):
                continue
            success.add(bits)
            open_set = {v for v, on in zip([a, b, *band, c], bits, strict=True) if on}
            seen = {w}
            for _ in range(8):
                seen |= set().union(*(triangle_check.near(v) for v in seen)) & open_set
            self.assertTrue(open_set & {a, b, c} <= seen)
        for bits in success:
            for i in range(8):
                self.assertIn((*bits[:i], True, *bits[i+1:]), success)

    def test_closed_middle_jump_charges(self):
        # Fix the bit a. Enumerate the route to r over g or b,h,m,g.
        s, q = Q(2, 5), Q(27, 25)
        group = (0, 0, ("T", (), ((1, 1, 1), (2, -1, 1))))
        hits = []
        for a in (False, True):
            mass = Q()
            for flags in product((False, True), repeat=5):
                b, h, m, g, r = flags
                if r and g and (a or b and h and m):
                    mass += s**sum(flags)*(1-s)**(5-sum(flags))
            hits.append(mass)
        self.assertEqual(hits, [s**5, s*s])
        for v in (Q(), s**3, s):
            for x in ((1, 2, 2), (2, 1, 1)):
                last = s*(q*x[1]+x[2]/q)/x[0]
                gain = (1-s)*(s+(1-s)*v)*(hits[1]-(1-s)*min(last, 1)*(hits[1]-hits[0]))
                self.assertEqual(gain, triangle_check.jump_saving(s, last, v))
                price = min(sum(x[j]*c for j, c in form) for form in triangle.closed_options(group, s, q, v))
                self.assertEqual(price, x[0]*(1-s-gain))

    def test_two_reach_credits_on_every_five_site_fan(self):
        # Four consecutive neighbours of x, labelled u, *, *, y, plus x.
        # Keep the reached pair with x closed as an extra event to check
        # the two savings against the original disjoint cases for w.
        s = Q(2, 5)
        theta, closed, fee = s**3, Q(1, 13), Q(1, 7)
        scale = 5**3*13*7
        a, b = int(scale*closed*(1-theta)), int(scale*(closed+s*fee))
        self.assertEqual((Q(a, scale), Q(b, scale)), ((1-theta)*closed, closed+s*fee))
        options = [triangle_check.joint_credit(s, theta, closed, fee, scale, (i, j), fan=True)
                   for i, j in product((0, a), (0, b))]
        for amount, fan in (((a+1, 0), True), ((0, b+1), True), ((0, 1), False)):
            with self.assertRaises(AssertionError):
                triangle_check.joint_credit(s, theta, closed, fee, scale, amount, fan=fan)
        for sources, chords in product(range(16), range(8)):
            edges = [3, 6, 12, 17, 18, 20, 24]+[e for j, e in enumerate((5, 9, 10)) if chords >> j & 1]
            mass = [Q()]*6
            for mask in range(32):
                seen = mask & sources
                for _ in range(4):
                    for edge in edges:
                        if edge & seen:
                            seen |= edge & mask
                u, x, y = bool(seen & 1), bool(seen & 16), bool(seen & 8)
                selector = u and not mask & 16
                events = u, selector, x, y, x and not mask & 8, selector and y
                weight = s**mask.bit_count()*(1-s)**(5-mask.bit_count())
                for j, event in enumerate(events):
                    if event:
                        mass[j] += weight
            m, e, _, _, _, reached = mass
            gain = closed*((1-s)*(1-theta)*m-e+reached)+s*fee*(reached-theta*e)
            for coeff in options:
                self.assertLessEqual(sum(k*v for k, v in zip(coeff, mass[:5], strict=True)), gain)

    def test_triangle_surcharge_includes_negative_heights(self):
        t, a, s = Q(27, 25), Q(107, 100), Q(2, 5)
        kernel = [{(i, h, None, Q(1), 0): Q(1, 20)} for i, h in enumerate((-4, 0, 4, 10))]
        laws = [ParentRow((Q(1),), {}, ())]*4
        args = (Q(1), kernel, [Q()]*4, t, s, laws, a)
        result = triangle.witness(*args)
        self.assertEqual(result, triangle.witness(*args, saved=result))
        self.assertEqual(list(map(Q, result["row_upper"])),
                         [max(t**h, a**(h-4)*t**4)/20 for h in (-4, 0, 4, 10)])
        for field, replacement in [("anchor", str(t)), ("row_upper", ["0"]*4)]:
            with self.assertRaises(ValueError):
                triangle.witness(*args, saved=dict(result, **{field: replacement}))

    def test_far_exception_requires_a_closed_middle(self):
        # Two adjacent successors have overlapping outer triples 012
        # and 234. Test all exterior target sets and optional extra edges
        # through the fixed complement, even when they cross.
        optional = (5, 9, 17, 10, 18, 20)
        for links in range(64):
            edges = [3, 6, 12, 24]+[e for i, e in enumerate(optional) if links >> i & 1]
            for targets in range(1, 32):
                for mask in range(32):
                    live = mask & targets
                    for _ in range(5):
                        for edge in edges:
                            if live & edge:
                                live |= mask & edge
                    if live & 7 and mask & 4 and not live & 28:
                        self.assertTrue(live & 1)
                        self.assertFalse(mask & 2)
                        # Removing the entire first triple except for the
                        # far site leaves its path to the target intact.
                        self.assertTrue(targets & 1)

    def test_second_detour_pair_prices(self):
        s = Q(2, 5)
        # Coin weights for the three different failed inner paths.
        bypass = {}
        for a, b in [(False, True), (False, False), (True, False)]:
            failed = Q()
            for flags in product((False, True), repeat=5):
                g, m, h, n, k = flags
                if not (a and h and n and k or g and m and h and (b or n and k)):
                    failed += s**sum(flags)*(1-s)**(5-sum(flags))
            bypass[a, b] = failed
        group = (0, 0, ("T", ((2, 2, 1), (3, -2, 1)), ((0, 1, 1), (1, -1, 1))))
        q = Q(27, 25)
        for side, terms in enumerate(triangle.pair_options(group, 1, q, s)):
            for x in ((1, 1, 1, 1), (3, 2, 2, 1)):
                b, c = s*q*x[0], s/q*x[1]
                far = s*s*q**(2-4*side)*x[2+side]
                both = b+c-s*s*((b, c)[side]-(1-s)*far)
                total = (both-(1-s)*c)*bypass[False, True]+(1-s)*c*bypass[False, False]
                total += s*c*bypass[True, False]
                self.assertEqual(sum(x[j]*v for j, v in terms), s*(1-s)*total)

    def test_charging_the_two_ends(self):
        unit, fees = outer.endpoint_fees()
        check.endpoint_monotonicity()
        for mask, price in fees.items():
            self.assertEqual(price, check.endpoint_charge([(mask >> j) & 1 for j in range(5)]))
        # The two nearest hits may both lie at one end. On a ring a
        # dense word can require the additional contributions of corners.
        for word in range(1, 1 << 13):
            line = word << 2
            paid = sum(fees[(line >> j) & 31] for j in range(13) if word >> j & 1)
            self.assertGreaterEqual(paid, unit)
            circle = (word >> 11) | line | ((word & 3) << 15)
            costs = [(circle >> j) & 31 for j in range(13)]
            total = sum(unit//v.bit_count() if j < 10 else fees[v]
                        for j, v in enumerate(costs) if v & 4)
            self.assertGreaterEqual(total, unit)
        self.assertEqual(fees[31], 0)
        self.assertGreater(fees[15], fees[13])  # changing an interior hit is different
        for d in (1, 2):
            self.assertEqual(outer.exterior(d, Q(3, 5), True), check.patterns(d, Q(3, 5), True))

    def test_paired_edge_charges_and_independent_averages(self):
        table = outer.pair_fees()
        self.assertEqual(check.verify_pair_fees(table), table)
        p = Q(59589, 100000)
        for role in (1, 2):
            self.assertEqual(outer.exterior(1, p, True, role), check.patterns(1, p, True, role, table))
        with self.assertRaises(ValueError):
            outer.exterior(2, p, True, 1)
        with self.assertRaises(ValueError):
            outer.exterior(1, p, False, 2)
        # Decrease the joint total, or make a price increase as a run extends.
        for index, value in ((0, 89), (1, 91), (4, -1), (2, 60.0)):
            altered = [[list(side) for side in row] for row in table]
            altered[0][0][index] = value
            with self.assertRaises(ValueError):
                outer.check_pair_fees(altered)
            with self.assertRaises(AssertionError):
                check.verify_pair_fees(altered)

    def test_matched_edge_orientation_on_real_mask(self):
        from site_exit_tubes import plan
        from site_priced_exit import parameters, support
        s, q = Q(149, 250), Q(623, 500)
        w = list(map(Q, (110, 80, 110, 74)))
        mask = [14, -11, 24]
        rec = parameters("H", mask, s, q, w)
        tubes, tasks = plan("H", mask, s, 1, 1)
        tubes.update(complete=True, selectors=[
            {"entrance": list(a), "site": list(z), "parent": list(u), "closed": None,
             "target": list(t), "num": 0, "peak": 0}
            for a, z, u, _, t, _ in tasks])
        kernel, laws, links = support(rec, tubes, [Q()]*4)
        _, types = entrance_types("H")
        sets = [[t for t in tubes["selectors"] if t["entrance"] == list(a)] for a in types]
        roots = [(a[0], 0, 0) for a in types]
        rates, groups = outer.model(kernel, laws, links["bridges"], sets, roots, s, q, w, pairs=True)
        self.assertEqual({k for k in rates if k.endswith(":pair")}, {"3:1:pair", "3:2:pair"})
        for window, count in zip(groups, (30, 30, 32, 32), strict=True):
            self.assertEqual(sum(v[0].endswith(":pair") for v in window.values()), 2*count)
            for k, (key, _, ids) in window.items():
                if key.endswith(":pair"):
                    peer, _, other = window[ids[3]]
                    self.assertEqual(other[3], k)
                    self.assertEqual(other[1], ids[4])
                    self.assertEqual(other[4], ids[1])
                    self.assertNotEqual(key, peer)

    def test_whole_routes_and_corner_pairs(self):
        cell, types = entrance_types("H")
        for key in types:
            root, _, graph = row_graph(cell, types, key, 14, -11, 24)
            entries = list(selectors("H", graph))
            plan = bridge_plan("H", cell, root, graph, entries)
            chain_discounts("H", cell, root, graph, entries, plan, Q(3, 5), {},
                            local_paths={}, joint=True, profiles=True)
            parents = {z: u for z, u, _, _ in entries}
            items = [{"site": z, "parent": u} for z, u in parents.items()]
            inside = set(graph[0])
            faces = {tuple(z) for z, *_ in plan["five"]}
            arcs = check.rim.paths(plan, parents, root)
            outer.check_components(plan, items, inside)
            check.check_routes(arcs, parents, faces, inside)
            strip.check_geometry(inside, root, plan)
            paths = {(tuple(b[0]), tuple(b[-1])): list(map(tuple, a)) for a, b in plan["paths"]}
            for site, left, right, d, _ in plan["five"]:
                z, l, r = map(tuple, (site, left, right))
                ll, = set(arcs[l])-{z}
                rr, = set(arcs[r])-{z}
                path = paths[ll, l]+paths[l, z][1:]+paths[z, r][1:]+paths[r, rr][1:]
                check.extra_path(d, path, root, inside)
                if d == 1 and key == (0, -1):
                    extra, = (check.near(path[6]) & inside)-set(path)
                    with self.assertRaisesRegex(ValueError, "invalid five-site"):
                        strip.check_geometry(inside, extra, plan)
                    with self.assertRaises(AssertionError):
                        check.extra_path(d, path, extra, inside)
                    break
            if key[0] == 0:
                self.assertTrue(all(len(arcs[z]) == 2 for z in parents))
                with self.assertRaisesRegex(ValueError, "disjoint corner pairs"):
                    outer.check_components(dict(plan, five=[(z,) for z in parents]), items, inside)
                with self.assertRaises(AssertionError):
                    check.check_routes(arcs, parents, set(parents), inside)
            z = next(iter(parents))
            with self.assertRaisesRegex(ValueError, "route hits"):
                outer.check_components(plan, items, inside | {z})
            with self.assertRaises(AssertionError):
                check.check_routes(arcs, parents, faces, inside | {z})

    def test_integrate_third_path_and_signed_envelopes(self):
        s = Q(1862, 3125)
        for kind, count in ((3, 2668), (4, 14934)):
            profiles, rows = strip.expansions(kind, s)
            self.assertEqual(len(rows), count)
            self.assertEqual(rows, check.mixtures(kind-2, s))
            # Unequal state prices detect mixing by unconditional weights
            # instead of probability times the central reach indicator.
            table = [[i+1, 1, 0, 1, 2, 3, 4, 2, 3] for i in range(len(profiles))]
            steps = [(0, Q(j+1, 7)) for j in range(9)]
            result = strip.constraints(str(kind)+":0", s, steps, table, [1])
            cost = [(m[:5], m[2]*sum(v*a for (_, v), a in zip(steps, row, strict=True)))
                    for m, row in zip(profiles, table, strict=True)]
            alt = check.average(kind-2, s, cost)
            for (mass, rhs), (m, price) in zip(result, alt, strict=True):
                # The checker can cancel a denominator against the
                # probability numerator before combining the wirings.
                self.assertGreater(min(mass[2], m[2]), 0)
                self.assertEqual(tuple(v*m[2] for v in mass), tuple(t*mass[2] for t in m))
                self.assertEqual(rhs*m[2]*outer.rim.GRID, price*mass[2])
            envelope = [-2, 3, 0, -4, 1]
            envelope[2] = outer.rim._shortfall(result, envelope)
            check.rim.verify_envelope(alt, envelope)
            envelope[2] -= 1
            with self.assertRaises(AssertionError):
                check.rim.verify_envelope(alt, envelope)

    def test_laws_and_conditional_payments(self):
        laws = outer.functions()
        self.assertEqual(len(laws), 146)
        self.assertEqual(laws, check.laws())
        for rule in laws:
            self.assertTrue(any(rule))
            for m, value in enumerate(rule):
                self.assertFalse(value & 1 and not m & 3)
                self.assertFalse(value & 2 and not m & 12)
                for bit in (1, 2, 4, 8, 16):
                    self.assertEqual(value & rule[m | bit], value)
        for d in (1, 2):
            s = Q(1491, 2500)
            rows = outer.exterior(d, s)
            self.assertEqual(rows, check.patterns(d, s))
            for resource, cost in rows:
                z, l, r, lt, rv, la, rb, ltc, rvc = resource
                self.assertTrue(0 < max(l, r) <= z <= l+r)
                self.assertTrue(0 <= ltc <= lt <= l and 0 <= rvc <= rv <= r)
                self.assertTrue(0 <= la <= l and 0 <= rb <= r)
                self.assertTrue(all(0 <= b <= a <= z for a, b in zip(cost[:16], cost[16:], strict=True)))

    def test_induced_exterior_and_third_step(self):
        examples = [
            ((1, -19, 22), (0, -18, 22), (1, -19, 23),
             [(0, -19, 22), (1, -19, 21), (0, -18, 21), (1, -18, 20)],
             [(0, -19, 23), (1, -20, 23), (0, -20, 24), (1, -20, 24)]),
            ((0, -17, 25), (1, -17, 24), (1, -16, 24),
             [(1, -18, 25), (0, -18, 25), (1, -19, 25), (0, -19, 25)],
             [(1, -17, 25), (0, -16, 25), (1, -16, 25), (0, -15, 25)])]
        for d, (z, u, v, left, right) in enumerate(examples, 1):
            steps = outer.face(z, u, left, right, d, v)
            blocked = (left[1], v if d == 1 else right[1])
            self.assertEqual([(t, a, n) for a, t, n in steps],
                             check.successors(z, u, d, [left, right], blocked))
            self.assertEqual([k for _, _, k in steps], [1, 1, 2, 2, 2, 2, 3, 3])
            self.assertTrue(all(t in check.near(a) for a, t, _ in steps))
            for bad in (left, [*right[:3], z], [*right[:3], left[2]]):
                with self.assertRaises(ValueError):
                    outer.face(z, u, left, bad, d, v)
                with self.assertRaises(AssertionError):
                    check.successors(z, u, d, [left, bad], blocked)

    def test_price_repairs_are_required(self):
        s = Q(1491, 2500)
        n = len(outer.rim.interior(3, s))
        table = [[outer.rim.GRID]+[0]*8 for _ in range(n)]
        outer.check_prices(3, s, table)
        check.payments(1, s, table, [Q(1)]*9)
        for bad in ([0]*9, [outer.rim.GRID, -1]+[0]*7, [outer.rim.GRID]+[0]*7):
            altered = [bad, *table[1:]]
            with self.assertRaises(ValueError):
                outer.check_prices(3, s, altered)
            with self.assertRaises(AssertionError):
                check.payments(1, s, altered, [Q(1)]*9)

    def test_anchor_must_contract_with_the_same_prices(self):
        # Only one exit, at height -1. The stronger tilt alone would pass.
        q, a, t = Q(1), Q(6, 5), Q(5, 4)
        rows = [{(i, -1, None, Q(1), 0): Q(1)} for i in range(4)]
        args = (rows, [ParentRow((q,), {}, ())]*4, [Q()]*4, Q(3, 5), q)
        rest = ({}, [{}]*4, {}, [1]*4, [[]]*4, {})
        strong, weak = outer.evaluate(*args, t, a, *rest)
        self.assertEqual(strong, [1/t]*4)
        self.assertEqual(weak, [t**2/a**3]*4)
        for invalid in (q, t, t+1):
            with self.assertRaises(ValueError):
                outer.evaluate(*args, t, invalid, *rest)
        strong, weak = outer.evaluate(*args, t, Q(11, 10), *rest)
        self.assertLess(max(strong), 1)
        self.assertGreater(largest({"row_upper": strong, "anchor_upper": weak}), 1)

    def test_two_exponentials_dominate_all_resources(self):
        # The auxiliary amplitude tends to zero only after the supremum bound.
        a, t = Q(6, 5), Q(5, 4)
        for y, h, delta, eps in product((-12, 0, 34), (-8, 13), range(-2, 4), (Q(1), Q(1, 10000))):
            rhs = t**delta*(t**(h-y)+(t/a)**2*eps*a**(h-y))
            actual = t**(h+delta-y)+eps*a**(h+delta-y)
            self.assertLessEqual(actual, rhs)
            self.assertEqual(actual == rhs, delta == -2)

    def test_joint_slack_rebalances_a_negative_height(self):
        # The first edge has a more expensive weak bound. The remaining
        # three edges give enough room to compensate via the common vector.
        a, t = Q(6, 5), Q(5, 4)
        rows = [{((i+1) % 4, h, None, Q(1), 0): Q(47, 50)/t**h}
                for i, h in enumerate((-1, 4, 4, 4))]
        args = (rows, [ParentRow((Q(1),), {}, ())]*4, [Q()]*4, Q(3, 5), Q(1),
                [{}]*4, {}, {}, [1]*4, t)
        old = fit(*args, cuts={}, words=True, anchor=a)
        self.assertLess(max(map(Q, old["row_upper"])), 1)
        self.assertGreater(largest(old), 1)
        result = fit(*args, cuts={}, words=True, anchor=a, joint=True)
        self.assertLess(largest(result), 1)
        self.assertEqual(result, fit(*args, saved=result, cuts={}, words=True, anchor=a))
        split = fit(*args, cuts={}, words=True, anchor=a, joint=True, split=True)
        self.assertIn("anchor_envelope", split)
        self.assertLess(largest(split), 1)
        self.assertEqual(split, fit(*args, saved=split, cuts={}, words=True, anchor=a))
        for key, data in [("anchor_dual", [[["reach", 0, 1, 1, 1]]]*4),
                          ("anchor_envelope", {"invalid": [0]*5})]:
            with self.assertRaises(ValueError):
                fit(*args, saved=dict(split, **{key: data}), cuts={}, words=True, anchor=a)

    def test_auxiliary_correction_does_not_change_strong_row(self):
        rows = [{(i, h, None, Q(1), k): Q(1, 10) for k, h in enumerate((-1, 2))} for i in range(4)]
        laws = [ParentRow((Q(1), Q(1)), {}, (("reach", 0, 1, 1),))]*4
        args = (rows, laws, [Q()]*4, Q(3, 5), Q(1), Q(5, 4), Q(6, 5),
                {}, [{}]*4, {}, [10]*4, [[]]*4, {})
        a, b = outer.evaluate(*args)
        c, d = outer.evaluate(*args, auxiliary=([[["reach", 0, 1, 1, 1]]]*4, {}))
        self.assertEqual(a, c)
        self.assertEqual([v-u for u, v in zip(b, d, strict=True)], [(Q(25, 24)**2)/250]*4)

    def test_direct_budget_with_a_zero_charge(self):
        from site_outer_joint import propose
        from site_rim_bound import corner_terms, reach_prices

        # The first reach has zero budget. Move its entire cost to the
        # second by P(second) >= s P(first), for both exponential weights.
        rows = [{(i, h, None, Q(1), k): Q() for k, h in enumerate((0, 1))} for i in range(4)]
        laws = [ParentRow((Q(1), Q(1)), {}, (("reach", 0, 1, 1),))]*4
        s, q, t, a = Q(3, 5), Q(1), Q(5, 4), Q(6, 5)
        args = (rows, laws, [Q(1, 5)]*4, s, q, t, a, {}, [{}]*4, {}, [1]*4, {})
        x, duals, envelopes = propose(*args, paid=[[Q(), Q(1)]]*4)
        self.assertEqual(envelopes, {})
        for rate in (a, t):
            for i, (row, law, dual) in enumerate(zip(rows, laws, duals, strict=True)):
                terms = corner_terms(row, law, rate/q, t, s)
                charges = reach_prices(terms, law, s, x, dual, i)
                self.assertEqual(charges[0], 0)
                self.assertLess(charges[1]*(t/rate)**2, 5*x[i])
        for invalid in ([[1]]*4, [[0, 0]]*4, [[0, 1]]*3, [[-1, 1]]*4):
            with self.assertRaisesRegex(ValueError, "bad H prices"):
                propose(*args, paid=invalid)


if __name__ == "__main__":
    unittest.main()
