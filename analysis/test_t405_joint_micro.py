"""Small exact checks for the joint T405 contact rules.

This test checks only the finite local geometry and the three-edge
simultaneous-reach inequality.  It makes no claim about a plane rate.
"""

import json
import unittest
from fractions import Fraction as Q
from pathlib import Path

from site_exit_tubes import plan as tube_plan, selectors
from site_induced_exit import entrance_types, row_graph
from site_parent_relations import joint_factor
import site_priced_exit as direct


ROOT = Path(__file__).resolve().parents[1]
PLAN_PATH = ROOT / "results/followup_a100/bk_v2/cover/plan_T405r9_long_10817.json"


def independent_joint_ratio(distance, occupation):
    """Enumerate all path wirings and nonempty source sets independently."""
    optional = [
        (i, j)
        for i in range(distance + 1)
        for j in range(i + 2, distance + 1)
    ]
    best = None
    for extra_mask in range(1 << len(optional)):
        edges = [(i, i + 1) for i in range(distance)]
        edges += [
            pair for bit, pair in enumerate(optional)
            if extra_mask >> bit & 1
        ]
        for source in range(1, 1 << (distance + 1)):
            both = Q()
            total = Q()
            for opened in range(1 << (distance + 1)):
                reached = opened & source
                while True:
                    previous = reached
                    for left, right in edges:
                        edge = (1 << left) | (1 << right)
                        if reached & edge:
                            reached |= opened & edge
                    if reached == previous:
                        break
                hits = int(bool(reached & 1)) + int(
                    bool(reached & (1 << distance))
                )
                mass = (
                    occupation ** opened.bit_count()
                    * (1 - occupation) ** (distance + 1 - opened.bit_count())
                )
                total += mass * hits
                both += mass * (hits == 2)
            if total:
                value = both / total
                best = value if best is None else min(best, value)
    return best


def t405_rows():
    plan = json.loads(PLAN_PATH.read_bytes())
    record = direct.parameters(
        "T",
        plan["mask"],
        Q(plan["p"]),
        Q(plan["tilt"]),
        list(map(Q, plan["weights"])),
    )
    cell, types = entrance_types("T", record["exit_rule"])
    skeleton, tasks = tube_plan("T", plan["mask"], Q(plan["p"]), 1, 1)
    skeleton.update(complete=True, selectors=[])
    for key, site, parent, closed, target, _ in tasks:
        skeleton["selectors"].append(
            dict(
                entrance=list(key),
                site=list(site),
                parent=list(parent),
                closed=None if closed is None else list(closed),
                target=list(target),
                num=0,
                peak=0,
            )
        )
    _, parents, links = direct.support(record, skeleton, [Q()] * 4)
    return plan, cell, types, parents, links


class T405JointTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan, cls.cell, cls.types, cls.parents, cls.links = t405_rows()

    def test_all_alternates_are_three_step_closed_parent_avoiding_paths(self):
        total = 0
        for key, law, witness in zip(
            self.types, self.parents, self.links["bridges"], strict=True
        ):
            root, _, graph = row_graph(self.cell, self.types, key, *self.plan["mask"])
            del root
            adjacency = {vertex: set() for vertex in graph[0]}
            for left, right in graph[1]:
                adjacency[left].add(right)
                adjacency[right].add(left)
            entries = list(selectors("T", graph))
            closed = {
                site: required
                for site, _, required, _ in entries
                if required is not None
            }
            alternates = witness["alternate"]
            self.assertEqual(len(alternates), 106)
            self.assertEqual(len(law.joint), len(alternates))
            self.assertEqual(len(law.fans), len(alternates))
            self.assertEqual(len(law.branches), len(alternates))
            for site, raw_route in alternates:
                site = tuple(site)
                route = [tuple(vertex) for vertex in raw_route]
                self.assertIn(site, closed)
                self.assertEqual(len(route), 4)
                self.assertTrue(all(vertex in graph[0] for vertex in route))
                self.assertTrue(
                    all(route[i + 1] in adjacency[route[i]] for i in range(3))
                )
                self.assertNotIn(closed[site], route)
                total += 1
            self.assertTrue(all(item[1] == 3 for item in law.joint))
            self.assertTrue(
                all(entries[item[0]][2] is not None for item in law.joint)
            )
        self.assertEqual(total, 4 * 106)

    def test_three_edge_joint_factor_by_independent_enumeration(self):
        occupation = Q(self.plan["p"])
        exact = independent_joint_ratio(3, occupation)
        self.assertEqual(exact, occupation**3 / (1 + occupation**2))
        self.assertEqual(exact, joint_factor(3, occupation))


if __name__ == "__main__":
    unittest.main()
