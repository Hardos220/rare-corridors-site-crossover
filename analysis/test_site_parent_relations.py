"""Exhaustive controls for the neighbouring-parent inequalities."""
from fractions import Fraction as Q
from itertools import product
import unittest
from unittest.mock import patch

from site_certificate_crosscheck import (alternate_patch, branch_price, check_fan, five_costs, five_price,
                                         neighbours)
from site_contact_profiles import branch_forms, fan_slacks, honeycomb_counts, honeycomb_forms
from site_exit_bridges import (alternate_probability, bridge_plan, chain_discounts,
                               continuation_rules)
from site_exit_tubes import selectors
from site_induced_exit import CLUSTER_RULE, RULE, entrance_types, row_graph
from site_parent_relations import (ParentRow, evaluate, forms, gate_savings, inequality,
                                   joint_factor, joint_profiles, parent_row, parent_witness)
from site_strip_certify import adjacency


class ParentTests(unittest.TestCase):
    def test_five_contact_profiles_and_primal_dual_agree(self):
        # The two libraries group configurations differently. Compare their
        # prices even when a capacity vanishes or both exceed one.
        self.assertEqual([len(honeycomb_counts(i)) for i in (1, 2)], [460, 535])
        for d, s in product((1, 2), (Q(1, 5), Q(599, 1000), Q(4, 5))):
            a, b, forms = honeycomb_forms(d, s)
            c, e, costs = five_costs(d, s)
            self.assertEqual((a, b), (c, e))
            for base, l, r in forms:
                self.assertGreaterEqual(min(base, l, r), 0)
                values = base, base+l, base+r, base+(l+r)/(2-s)
                for x, y in zip(values, costs, strict=True):
                    self.assertGreaterEqual(x, y)
            for left, right in product(map(Q, ("0", "2/5", "3/5", "1", "5/4")), repeat=2):
                price = min(v+l*left+r*right for v, l, r in forms)
                self.assertEqual(price, five_price(costs, s, left, right))
        with self.assertRaises(ValueError):
            honeycomb_counts(3)

    def test_triangular_fan_polynomial_and_probabilities(self):
        coefficients = fan_slacks()
        self.assertEqual(len(coefficients), 11)
        self.assertIn((0,)*7, coefficients)
        self.assertGreaterEqual(min(map(min, coefficients)), 0)
        for value in (Q(1, 100), Q(2, 5), Q(401, 1000), Q(99, 100)):
            check_fan(value)

    def test_branch_credits_for_every_increasing_four_bit_suffix(self):
        # Fix the left/right bits so only the side under test is open.
        # Bit zero is either the second exterior site or a reached parent
        # that the path has to avoid. Other bits can also affect the suffix.
        laws = [0]
        for i in range(16):
            above = sum(1 << j for j in range(16) if i | j == j)
            laws += [event | above for event in laws if not event >> i & 1]
        self.assertEqual(len(set(laws)), 168)
        for s in (Q(1, 5), Q(3, 5), Q(4, 5)):
            masses = [s**k*(1-s)**(4-k) for k in range(5)]
            pm = [masses[i.bit_count()] for i in range(16)]
            for length in (1, 2, 3):
                # Conditional on reach of this adjacent parent. We allow
                # either a reached or a missing second contact.
                contact = length == 1
                lower = (Q(1, 2)-s**3/6 if contact else (1-s)*s**(length-2)/2)
                for further in (False, True):
                    def charge(i, contact=contact, length=length, further=further):
                        need = (1 << (length-1))-1
                        hit = i & need == need
                        second = (i & 14 == 14 if contact else i & 7 == 7)
                        return Q(1, 1+hit+int(further and second))
                    base = sum(v*charge(i) for i, v in enumerate(pm))
                    for event in laws:
                        whole = sum(v for i, v in enumerate(pm) if event >> i & 1)
                        blocked = sum(v for i, v in enumerate(pm) if event >> (i & ~1) & 1)
                        charged = sum(v*charge(i) for i, v in enumerate(pm)
                                      if event >> (i & ~int(contact)) & 1)
                        self.assertLessEqual(charged, base*whole-lower*(whole-blocked))

    def test_honeycomb_branch_dual_and_primal(self):
        for d, s in product((1, 2), (Q(1, 5), Q(599, 1000), Q(4, 5))):
            l, r, options = branch_forms(d, s)
            a, b, costs = five_costs(d, s)
            self.assertEqual((l, r), (a, b))
            for left, right, g, h in product((Q(), Q(2, 5), Q(5, 4)), repeat=4):
                price = min(base+x*left+y*right+u*g+v*h for base, x, y, u, v in options)
                self.assertEqual(price, branch_price(costs, d, s, left, right, g, h))
                self.assertLessEqual(price, five_price(costs, s, left, right))

    def test_triangular_branch_pair_with_closed_successor(self):
        # For the two remaining neighbours the union of their outer
        # rings is a path of five sites. Consider every source set on it.
        for s in (Q(2, 5), Q(3, 5)):
            pm = [s**k*(1-s)**(7-k) for k in range(8)]
            for sources in range(1, 32):
                total = Q()
                hits = [Q(), Q()]
                for mask in range(128):
                    live = mask & sources
                    for _ in range(4):
                        live |= ((live << 1) | (live >> 1)) & mask & 31
                    mass = pm[mask.bit_count()]
                    lo = bool(mask & 32 and live & 7)
                    hi = bool(mask & 64 and live & 28)
                    hits[0] += mass*lo
                    hits[1] += mass*hi
                    total += mass*(lo or hi)
                for side, far in enumerate((1, 16)):
                    via_far = s*s*bool(sources & far)
                    self.assertLessEqual(total, sum(hits)-s*s*(hits[side]-via_far))

    def test_branch_and_fan_share_the_extra_allowance(self):
        s, q = Q(2, 5), Q(11, 10)
        pair = ((0, 0, Q(1)), (0, 0, Q(1)))
        parent = ParentRow((Q(1),)*5, {}, (),
                           ((0, 3, None, ((0, 1), (1, 1), (2, -1), (3, 1))),),
                           fans=((0, 4, 1),), branches={0: (pair, pair)})
        kernel = {(0, 0, None, Q(1), k): Q(1, 10) for k in range(5)}
        terms = forms(kernel, parent, Q(1), q, s)
        # r1=r2=s and R1=R2=s²; both choices of side give the same U.
        bound = 1000*(1-s)/s*(1-2*s+s*s*(s-s*s))
        branch = ["branch", 0, 4, 1, int(bound)]
        fan = ["fan", 0, 4, 1, 1000+int(bound)]
        def cost(dual):
            return evaluate([terms], [parent], [Q()], s, [1000], [dual])
        self.assertEqual(cost([branch, fan]), cost([fan, branch]))
        self.assertLess(cost([branch]), cost([]))
        with self.assertRaisesRegex(ValueError, "excessive branch"):
            cost([[*branch[:-1], int(bound)+1]])
        with self.assertRaisesRegex(ValueError, "excessive fan"):
            cost([fan])
        with self.assertRaisesRegex(ValueError, "repeated"):
            cost([branch, branch])

    def test_fan_interpolation_limit(self):
        # The four signed terms have to use the same share of the
        # continuation price. A larger share invalidates the comparison.
        s, q = Q(2, 5), Q(11, 10)
        parent = ParentRow((Q(1),)*5, {}, (),
                           ((0, 3, None, ((0, 1), (1, 1), (2, -1), (3, 1))),),
                           fans=((0, 4, 1),))
        kernel = {(0, 0, None, Q(1), k): Q(1, 10) for k in range(5)}
        terms = forms(kernel, parent, Q(1), q, s)
        def bound(value):
            dual = [["fan", 0, 4, 1, value]] if value else []
            return evaluate([terms], [parent], [Q()], s, [10], [dual])[0]
        self.assertEqual(2*bound(5), bound(0)+bound(10))
        self.assertNotEqual(bound(0), bound(10))
        with self.assertRaisesRegex(ValueError, "excessive fan"):
            bound(11)

    def test_joint_probability_for_all_wirings(self):
        self.assertEqual([len(joint_profiles(d)) for d in (1, 2, 3)], [2, 6, 21])
        for s, d in product((Q(1, 5), Q(401, 1000), Q(599, 1000), Q(99, 100)), (1, 2, 3)):
            self.assertEqual(joint_factor(d, s), s**d/(1+s**(d-1)))
        with self.assertRaises(ValueError):
            joint_factor(4, Q(1, 2))

    def test_closed_parent_joint_credit(self):
        # v,u,x lie in this order along the rim. When u is closed, v
        # and x are connected by a separate path of three edges.
        for s in (Q(1, 5), Q(2, 5), Q(4, 5)):
            for access in range(1, 32):
                mz = mw = first = high = other = together = Q()
                for bits in range(32):
                    reached = bits & access
                    for _ in range(4):
                        for edge in (3, 6, 9, 24, 20):
                            if reached & edge:
                                reached |= edge & bits
                    m = s**bits.bit_count()*(1-s)**(5-bits.bit_count())
                    v, u, x = (bool(reached & flag) for flag in (1, 2, 4))
                    first += m*u
                    high += m*x
                    mz += m*(v and not bits & 2)
                    mw += m*(u and not bits & 4)
                    other += m*(x and not bits & 2)
                    together += m*(v and x and not bits & 2)
                self.assertEqual(other, high-first+mw)
                self.assertGreaterEqual(together, joint_factor(3, s)*(mz+high-first+mw))

    def test_honeycomb_two_layers(self):
        # Allow arbitrary direct access at the second layer and, if either
        # group was reached, grant access to every open vertex of both.
        for s, n, m in product((Q(1, 5), Q(3, 5), Q(4, 5)), (1, 2), (1, 2)):
            for access in range(1, 1 << (n+m)):
                single = double = Q()
                for mask in range(1 << (n+m)):
                    if not mask & access:
                        continue
                    k = mask.bit_count()
                    mass = s**k*(1-s)**(n+m-k)
                    if mask % (1 << n) and mask >> n:
                        double += mass*(2*s-s*s)
                    else:
                        single += mass*s
                # Set the payoff for single availability to one and for
                # double availability to zero to recover the mixing weight.
                lo, hi = gate_savings(Q(1), (Q(0), max(n, m), Q(1), Q(1)), s)
                self.assertEqual(lo, hi)
                self.assertLessEqual(lo, single/(single+double))
                self.assertGreater(lo, 0)

    def test_triangular_alternates_by_two_enumerations(self):
        cell, types = entrance_types("T", CLUSTER_RULE)
        nbr = adjacency(cell)
        root, _, graph = row_graph(cell, types, next(iter(types)), 4, -4, 5)
        entries = list(selectors("T", graph))
        plan = bridge_plan("T", cell, root, graph, entries)
        p = Q(2, 5)
        _, old = chain_discounts("T", cell, root, graph, entries, plan, p)
        _, new = chain_discounts("T", cell, root, graph, entries, plan, p, local_paths={})
        self.assertEqual(set(old), set(new))
        self.assertTrue(any(new[z] > old[z] for z in old))
        inside = set(graph[0])
        closed = {z: u for z, _, u, _ in entries if u is not None}
        for site, route in plan["alternate"]:
            z, a, b = tuple(site), tuple(route[0]), tuple(route[-1])
            prob = alternate_probability(nbr, inside, a, b, closed[z], p)
            self.assertEqual(prob, alternate_patch(inside, a, b, closed[z], p))
            if z in new:
                self.assertEqual(new[z], p*prob)

    def test_triangular_common_neighbour(self):
        # Enumerate paths from two adjacent exits to any nonempty set of
        # terminals on their second ring. The larger budget gets one extra
        # edge. Its last-neighbour event excludes the entire first ring.
        z = (0, 0, 0)
        y, v = (0, 1, -1), (0, 1, -2)
        nbr = lambda x: neighbours("T", x)
        ring = (nbr(y) | nbr(v))-nbr(z)-{z}
        self.assertEqual(len(ring), 5)
        sites = sorted(ring | {y, v})
        for start, other in ((y, v), (v, y)):
            common, = ring & nbr(start) & nbr(other)
            far, = (ring & nbr(start))-nbr(common)-{common}
            for access in range(1, 1 << len(ring)):
                active = {u for i, u in enumerate(sorted(ring)) if access >> i & 1}
                for s in (Q(2, 5), Q(2, 3)):
                    union = first = enlarged = exception = Q()
                    for bits in range(1 << len(sites)):
                        opened = {u for i, u in enumerate(sites) if bits >> i & 1}
                        mass = s**len(opened)*(1-s)**(len(sites)-len(opened))
                        def route(a, allowed, length, opened=opened, active=active):
                            reached = {a} & opened
                            for _ in range(length):
                                reached |= set().union(*(nbr(t) for t in reached)) & allowed & opened
                            return bool(reached & active)
                        left = route(start, ring, 2)
                        right = route(other, ring, 2)
                        union += mass*(left or right)
                        first += mass*left
                        enlarged += mass*route(other, ring, 3)
                        exception += mass*(start in opened and route(far, ring-nbr(start), 2))
                    self.assertLessEqual(union, enlarged+(1-s*s)*first+s*s*exception)

    def test_all_access_patterns(self):
        # Remove two adjacent vertices u,v and hold all other occupations
        # fixed. Either, both or neither can be reached when tested alone.
        for s, a, b in product((Q(1, 5), Q(2, 5), Q(2, 3)), (False, True), (False, True)):
            masses = [Q()]*3
            for u, v in product((0, 1), repeat=2):
                m = s**(u+v)*(1-s)**(2-u-v)
                if u and a or v and b:
                    masses[0] += m*u
                    masses[1] += m*v
                    masses[2] += m*v*(1-u)
            keys = [("reach", 0, 1, 1), ("reach", 1, 0, 1), ("open", 0, 2, 0),
                    ("closed", 1, 2, 0), ("lower", 0, 1, 2), ("upper", 0, 1, 2)]
            for key in keys:
                self.assertGreaterEqual(sum(masses[i]*v for i, v in inequality(key, s)), 0)

    def test_small_masks_against_enumeration(self):
        s = Q(2, 5)
        shared = 0
        for f, rule in (("H", RULE), ("T", CLUSTER_RULE)):
            cell, types = entrance_types(f, rule)
            index = {key: i for i, key in enumerate(types)}
            for key, i in index.items():
                root, _, graph = row_graph(cell, types, key, 2, -1, 1)
                entries = list(selectors(f, graph))
                plan = bridge_plan(f, cell, root, graph, entries)
                weights = list(map(Q, (7, 9, 12, 13)))
                # A small H mask has too little distance for a two-edge
                # exterior route. Its interior inequalities still apply.
                rules = {}
                if f == "T":
                    one, _ = chain_discounts(f, cell, root, graph, entries, plan, s)
                    rules = continuation_rules(f, cell, entries, plan, one, {}, s, index, weights)
                row = parent_row(entries, plan, rules, index, weights, i, Q(5, 4))
                vertices, edges, _ = graph
                mass = [Q() for _ in entries]
                others = set(vertices)-{root}
                for bits in product((0, 1), repeat=len(others)):
                    opened = {root} | {v for v, bit in zip(others, bits, strict=True) if bit}
                    reached = {root}
                    while True:
                        added = {v for edge in edges if reached.intersection(edge)
                                 for v in edge if v in opened}-reached
                        if not added:
                            break
                        reached.update(added)
                    m = s**len(opened)*(1-s)**(len(vertices)-len(opened))
                    for k, (_, v, closed, _) in enumerate(entries):
                        if v in reached and closed not in opened:
                            mass[k] += m
                for relation in row.relations:
                    self.assertGreaterEqual(sum(mass[k]*v for k, v in inequality(relation, s)), 0)
                for a, b in row.shared.items():
                    shared += 1
                    self.assertEqual(entries[a][1], entries[b][1])
                    self.assertLessEqual(mass[b], (1-s)*mass[a])
        self.assertGreater(shared, 0)

    def test_shared_charge_and_clipped_prices(self):
        # Different original costs at the two exits must cancel after
        # moving the term for the shared selector to its actual event.
        s, q, t = Q(2, 5), Q(11, 10), Q(99, 100)
        rule = "T", (), ((0, 1, Q(4, 5)), (0, -2, Q(3, 4)))
        parent = ParentRow((Q(2), Q(5)), {0: 1}, (("closed", 0, 1, 0),))
        kernel = {(0, 1, rule, Q(4, 5), 0): Q(1, 5), (0, 3, None, Q(1), 1): Q(1, 4)}
        args = forms(kernel, parent, t, q*t, s)
        r2, r3 = s*q*t*Q(4, 5), s/(q*t)**2*Q(3, 4)
        extra = min(s-s**3, s*(1-s)*(r2+(1+s)*r3))
        a, b = t*(1-s), t**3+t*extra*Q(2, 5)
        for coefficient in (0, 3, 20):
            dual = [["closed", 0, 1, 0, coefficient]] if coefficient else []
            u, v = a+coefficient*(1-s)/2, max(0, b-Q(coefficient, 5))
            self.assertEqual(evaluate([args], [parent], [Q(1, 7)], s, [1], [dual]),
                             [(u+v)/4+max(u, v)/7])
        for bad in (["closed", 1, 0, 0, 3], ["closed", 0, 1, 0, -1], ["open", 0, 1, 0, 2]):
            with self.assertRaises(ValueError):
                evaluate([args], [parent], [Q(1, 7)], s, [1], [[bad]])

    def test_solver_is_only_a_proposal(self):
        s, q = Q(2, 5), Q(6, 5)
        parent = ParentRow((Q(1), Q(1)), {}, (("reach", 0, 1, 0),))
        row = {(0, 1, None, Q(1), 0): Q(1, 4), (0, -1, None, Q(1), 1): Q(1, 4)}
        args = q, [row], [Q(2, 5)], Q(13, 10), s, [parent]
        proof = parent_witness(*args)
        self.assertTrue(proof["parent_dual"][0])
        self.assertLess(Q(proof["row_upper"][0]), 1)
        with patch("site_parent_relations.search", side_effect=AssertionError):
            self.assertEqual(parent_witness(*args, saved=proof), proof)
            with self.assertRaises(ValueError):
                parent_witness(*args, saved=dict(proof, parent_dual=[[]]))
        with patch("site_parent_relations.search", return_value=([1], [[]])):
            self.assertIsNone(parent_witness(*args))


if __name__ == "__main__":
    unittest.main()
