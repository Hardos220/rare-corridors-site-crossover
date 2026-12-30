"""Exact controls for H contact prices, branch intervals and occupied clusters."""
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm
import unittest

from site_contact_profiles import branch_forms
from site_gate_bound import LAWS, check_prices, dot, inequalities, propose
from site_gate_crosscheck import exterior_rows, verify_table
from site_parent_relations import ParentRow
from site_price_obstruction import GATE_Q, MIXTURES, PROBES, branch_lower, gate_lower, shadow, steps
from site_priced_exit import pair_sum, reconstruct
from site_strip_certify import SCALE
from test_site_priced_exit import plan


def cluster_sum(row, p):
    """Sum all assignments using recursive deletion and contraction.

    Attach two always-present leaves to the root and to one selected parent.
    A closed vertex disappears; an open one makes its neighbours a clique.
    Equal remaining graphs share the entire sum over their future assignments.
    """
    root, (vertices, edges, _), entries, prices = row
    index = {v: i for i, v in enumerate(sorted(vertices, key=lambda v: (v[2], v[1], v[0])))}
    n = len(vertices)
    neighbours = [0]*(n+2)
    for u, v in edges:
        neighbours[index[u]] |= 1 << index[v]
        neighbours[index[v]] |= 1 << index[u]
    unit = lcm(*(v.denominator for v in prices))
    rewards = [0]*len(vertices)
    for (_, v, closed, _), price in zip(entries, prices, strict=True):
        assert closed is None
        rewards[index[v]] += int(unit*price)
    a, b = p.numerator, p.denominator
    norms = [b**k for k in range(n+1)]

    @lru_cache(maxsize=None)
    def visit(graph):
        if graph[-1] & (1 << n):
            return norms[len(graph)-2]
        if graph[-1] == 0 or graph[-2] == 0:
            return 0
        j = n+2-len(graph)
        near = graph[0]
        closed = tuple(m & ~(1 << j) for m in graph[1:])
        opened = list(closed)
        for k, m in enumerate(graph[1:]):
            if m & (1 << j):
                opened[k] |= near ^ (1 << (j+1+k))
        return a*visit(tuple(opened))+(b-a)*visit(closed)

    neighbours[index[root]] |= 1 << n
    neighbours[n] = 1 << index[root]
    total = 0
    for j, reward in enumerate(rewards):
        if not reward:
            continue
        graph = neighbours.copy()
        graph[j] |= 1 << (n+1)
        graph[n+1] = 1 << j
        total += reward*visit(tuple(graph))
        visit.cache_clear()
    return Q(total, unit*norms[-1])


class GateTests(unittest.TestCase):
    def test_exhaustive_honeycomb_charges(self):
        p = Q(3, 5)
        proposal = plan("H", p, (3, -3, 4))
        for row in reconstruct(proposal):
            self.assertEqual(len(row[1][0]), 53)
            expected = cluster_sum(row, p)
            upper, _ = pair_sum(proposal, row, None, 100000, None)
            self.assertGreater(expected, 0)
            self.assertGreaterEqual(Q(upper, SCALE), expected)
            self.assertLess(Q(upper, SCALE)-expected, Q(1, 10**23))

    def test_all_monotone_laws(self):
        for s in (Q(3, 5), Q(298597, 500000)):
            for d in (1, 2):
                rows = inequalities(d, s)
                brute = exterior_rows(d, s)
                self.assertEqual(len(rows), 36)
                self.assertEqual(rows, tuple(brute[k] for k in (None, *LAWS[1:])))
                prices = propose(rows, (1, s, s, s**2, s**2))
                verify_table(d, s, prices)
                for invalid in ((Q(),)*5, (-1, *prices[1:]), prices[:4]):
                    with self.assertRaises(ValueError):
                        check_prices(rows, invalid)
                    with self.assertRaises(AssertionError):
                        verify_table(d, s, invalid)

    def test_interval_penalty_encloses_all_four_choices(self):
        q = PROBES["H"][4]
        first = ((0, -1, Q(4, 5)), (1, 1, Q(5, 4)))
        far = ((2, -2, Q(2, 3)), (3, 2, Q(3, 2)))
        lo, hi = Q(149, 250), Q(597, 1000)
        for d in (1, 2):
            lower = branch_lower(d, first, far, lo, hi)
            for s in (lo, (lo+hi)/2, hi):
                objective = (1, *steps(first, q, s, 1), *steps(far, q, s, 2))
                exact = min(dot(v, objective) for v in branch_forms(d, s)[2])
                self.assertGreaterEqual(exact, lower)
                self.assertEqual(branch_lower(d, first, far, s, s), exact)

    def test_second_selector_requires_a_closure(self):
        law = ParentRow((1, 1), {}, (("open", 0, 1, 0),))
        masses = [Q(1, 20), Q(1, 5)]
        self.assertEqual(shadow(law, masses, Q(2, 5), Q(1, 2)), [Q(1, 20)]*2)
        other = law._replace(relations=(("reach", 1, 0, 1),))
        self.assertIsNone(shadow(other, masses, Q(2, 5), Q(1, 2)))

    def test_gate_price_lower_bound_for_every_mixture(self):
        first = ((0, -1, Q(4, 5)), (1, 1, Q(5, 4)))
        far = ((2, -2, Q(2, 3)), (3, 2, Q(3, 2)))
        lo, hi = Q(149, 250), Q(597, 1000)
        for d, j in MIXTURES:
            lower = gate_lower(d, j, first, far, lo, hi)
            self.assertGreater(lower, 0)
            self.assertEqual(lower, gate_lower(d, j, first, far, lo, hi, True))
            for s in (lo, (lo+hi)/2, hi):
                objective = (1, *steps(first, GATE_Q, s, 1), *steps(far, GATE_Q, s, 2))
                prices = propose(inequalities(d, s), objective)
                self.assertGreaterEqual(dot(prices, objective), lower)


if __name__ == "__main__":
    unittest.main()
