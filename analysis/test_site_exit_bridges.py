"""Small controls for overlap of continuations from neighbouring exits."""
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from site_cover_bracket import main
from site_certificate_crosscheck import check_arcs, row_proof
from site_exit_bridges import (bridge_plan, chain_discounts, component_rebate, conditioned_pair,
                              continuation_cost, continuation_rules, discounts, local_discounts,
                              neighbourhood)
from site_exit_tubes import calculate, checked_refinement, refine, selectors, step_image, step_operators
from site_induced_exit import CLUSTER_RULE, RULE, certify, entrance_types, row_graph
from site_strip_certify import adjacency


class BridgeTests(unittest.TestCase):
    def test_honeycomb_availability_bound(self):
        # The set of available neighbours is random and can depend on
        # exactly the same auxiliary bits that witness an overlap.
        from itertools import product
        laws = [frozenset(i for i in range(4) if (mask >> i) & 1)
                for mask in range(16)]
        laws = [a for a in laws if all(x | y in a for x in a for y in range(4))]
        self.assertEqual(len(laws), 6)
        one = [({0}, {0, 2}), ({1}, {1, 3})]
        extensions = [({0, 1}, {0, 2, 3}), None]
        for p, s in [(Q(3, 5), Q(3, 5)), (Q(3, 5), Q(2, 3))]:
            delta = component_rebate(one, extensions, {0, 1}, {0, 1}, p)
            single = min(component_rebate(one, extensions, {0, 1}, {i}, p) for i in range(2))
            slope = (single-delta)*(2-p)/p
            self.assertGreater(slope, 0)
            self.assertLess(slope, 1-single)
            law = "H", (1-single-slope, slope), ((0, 0, Q(1)), (1, 0, Q(1)))
            a, b, c = continuation_cost(law, s, Q(1))
            # Average over both whole fields, with either interior
            # neighbour able to give a path back to the root.
            for inner in (1, 2, 3):
                values = defaultdict(Q)
                for i, j in product(range(4), range(16)):
                    if not i & inner:
                        continue
                    e = bool(i & 1 and j & 1 and j & 4)
                    f = bool(i & 2 and j & 2 and j & 8)
                    g = bool(e and i & 2 and j & 8)
                    n = i.bit_count()+j.bit_count()
                    values[j] += (s**n*(1-s)**(6-n) / (1-(1-s)**inner.bit_count())
                                  / min(3, 1+e+f+g))
                for left, right in product(laws, repeat=2):
                    actual = sum(v for j, v in values.items()
                                 if (j & 1 and j >> 2 in left) or (j & 2 and j >> 2 in right))
                    def prob(event, s=s):
                        return sum(s**j.bit_count()*(1-s)**(2-j.bit_count()) for j in event)
                    total = s*(prob(left)+prob(right))-s*s*prob(left & right)
                    self.assertLessEqual(actual, a*total+b*prob(left)+c*prob(right))

    def test_shared_parent_first_steps(self):
        # Enumerate the available last neighbours and the four local
        # bits w, y1, y2, y3. Permit adversarial choice among open routes.
        for p in (Q(2, 5), Q(3, 5)):
            law = "T", (), ((0, 0, Q(1)), (1, 0, Q(1)))
            a, b, c = continuation_cost(law, p, Q(1))
            for active in range(1, 8):
                unskipped = Q()
                for bits in range(16):
                    w, y1, y2 = (bits >> i & 1 for i in range(3))
                    available = (bits >> 1) & active
                    if not available:
                        continue
                    n = bits.bit_count()
                    mass = p**n*(1-p)**(4-n)
                    unskipped += mass*p*(not w)
                    for i in (1, 2, 3):
                        if available & (1 << (i-1)) and not all([w, y1, y2][:i]):
                            unskipped += mass*(1-p)
                            break
                total = 1-(1-p)**active.bit_count()
                self.assertLessEqual(unskipped, a*total+b*bool(active & 2)+c*bool(active & 4))

    def test_step_grouping_and_residual(self):
        p, q, ratio = Q(2, 5), Q(11, 10), Q(101, 100)
        x = [17, 19, 11, 13]
        cell, types = entrance_types("T", CLUSTER_RULE)
        index = {key: i for i, key in enumerate(types)}
        weights = list(map(Q, [125, 112, 87, 75]))
        root, _, graph = row_graph(cell, types, next(iter(types)), 4, -4, 5)
        entries = list(selectors("T", graph))
        plan = bridge_plan("T", cell, root, graph, entries)
        gains, _ = chain_discounts("T", cell, root, graph, entries, plan, p)
        rules = continuation_rules("T", cell, entries, plan, gains, {}, p, index, weights)
        self.assertTrue(rules)
        row = defaultdict(Q)
        direct, worst = Q(), Q()
        for z, _, closed, target in entries:
            if closed is not None:
                continue
            j = index[target]
            cost = cap = 1-gains.get(z, Q())
            if z in rules:
                _, path = next(v for v in plan["detours"] if tuple(v[0]) == z)
                def r(y, z=z, j=j):
                    k = index[0, z[2]-y[2]]
                    return p*(q*ratio)**(y[2]-z[2])*weights[k]*x[k]/(weights[j]*x[j])
                cost = min(cost, 1-p+p*(1-p)**2*(r(path[2])+(1+p)*r(path[3])))
            row[j, z[2], rules.get(z), cap] += cap/100
            price = cost*ratio**z[2]*x[j]
            direct += price/100
            worst = max(worst, price)
        op = step_operators([row]*4, [Q(1, 2)]*4, ratio, q*ratio, p)
        self.assertEqual(step_image(op, x), [direct+worst/2]*4)

    def test_component_rebate_by_open_subsets(self):
        from itertools import product
        # Both directions have two successive arcs. The longer paths share
        # a site to exercise the union of required opens, not independence.
        one = [({0}, {0, 2}), ({1, 2}, {1})]
        extended = [({0, 3}, {0, 2, 3}), ({1, 2, 3}, {1, 3})]
        for p in (Q(2, 5), Q(3, 5)):
            samples = []
            for i, j in product(range(16), repeat=2):
                bits = [{t for t in range(4) if a >> t & 1} for a in (i, j)]
                def success(m, bits=bits):
                    return all(req <= actual for req, actual in zip(m, bits, strict=True))
                k = sum(success(m) for m in one+extended)
                n = sum(map(len, bits))
                samples.append((i, j, p**n*(1-p)**(8-n), 1-Q(1, min(3, k+1))))
            # Increasing events requiring either, one specified bit, or both.
            events = [{1, 2, 3}, {1, 3}, {2, 3}, {3}]
            values = []
            for a, b in product(events, repeat=2):
                subset = [(w, v) for i, j, w, v in samples if i & 3 in a and j & 3 in b]
                values.append(sum(w*v for w, v in subset)/sum(w for w, _ in subset))
            self.assertEqual(component_rebate(one, extended, {0, 1}, {0, 1}, p), min(values))

    def test_honeycomb_components_and_length_budget(self):
        from itertools import product
        for opened in product((False, True), repeat=7):
            for start in range(8):
                seen, queue = {start}, [start]
                for v in queue:
                    for w in (v-1, v+1):
                        if 0 <= w < 8 and opened[min(v, w)] and w not in seen:
                            seen.add(w)
                            queue.append(w)
                # Only the first two successful connectors in either
                # direction are needed to certify the union charge.
                paid = sum(Q(1, min(3, len(seen))) for w in seen if abs(w-start) <= 2)
                self.assertGreaterEqual(paid, 1)
        cell, types = entrance_types("H")
        for key in types:
            root, _, graph = row_graph(cell, types, key, 5, -3, 5)
            items = list(selectors("H", graph))
            plan = bridge_plan("H", cell, root, graph, items)
            gains, second = chain_discounts("H", cell, root, graph, items, plan, Q(3, 5))
            self.assertFalse(second)
            self.assertTrue(all(isinstance(x, Q) and 0 < x < 1 for x in gains.values()))
            plan["paths"].pop()
            with self.assertRaisesRegex(ValueError, "reversible"):
                chain_discounts("H", cell, root, graph, items, plan, Q(3, 5))

    def test_triangular_chains_all_prefix_choices(self):
        cell, types = entrance_types("T", CLUSTER_RULE)
        nbr = adjacency(cell)
        for key in types:
            root, _, graph = row_graph(cell, types, key, 5, -4, 7)
            entries = list(selectors("T", graph))
            plan = bridge_plan("T", cell, root, graph, entries)
            p = Q(2, 5)
            gains, secondary = chain_discounts("T", cell, root, graph, entries, plan, p)
            self.assertTrue(gains and secondary)
            self.assertLess(len(gains), len(plan["paths"]))
            route = {tuple(b[0]): (tuple(b[-1]), tuple(a[-1])) for a, b in plan["paths"]}
            detours = {tuple(z): list(map(tuple, path)) for z, path in plan["detours"]}
            for start in gains:
                ball, distance = {root}, 0
                while start not in ball:
                    ball = set().union(*(neighbourhood(nbr, v) for v in ball))
                    distance += 1
                queue = [(start, False, {start}, 0), (start, True, {start}, 0)]
                for z, second, prefix, cost in queue:
                    self.assertLessEqual(cost, distance)
                    if z not in gains:
                        continue
                    w, x = route[z]
                    self.assertGreater(w[2], z[2])
                    self.assertFalse((prefix-{w}) & neighbourhood(nbr, x))
                    queue.append((w, False, prefix | {w}, cost+1))
                    if not second and z in detours:
                        queue.append((w, True, prefix | set(detours[z]), cost+2))
                        self.assertEqual(gains[z], p*p+(1-p)*p**3)

    def test_joint_triangular_budget_all_detour_patterns(self):
        # Check both possible starting selectors and all legal strings of
        # direct and detour steps, independently of the greedy construction.
        cell, types = entrance_types("T", CLUSTER_RULE)
        nbr = adjacency(cell)
        root, _, graph = row_graph(cell, types, next(iter(types)), 5, -4, 7)
        entries = list(selectors("T", graph))
        plan = bridge_plan("T", cell, root, graph, entries)
        p = Q(2, 5)
        gains = chain_discounts("T", cell, root, graph, entries, plan, p, {},
                                local_paths={}, joint=True)
        route = {tuple(b[0]): tuple(b[1]) for _, b in plan["paths"]}
        detours = {tuple(z) for z, _ in plan["detours"]}
        expected = {}
        for start in route:
            ball, distance = {root}, 0
            while start not in ball:
                ball = set().union(*(neighbourhood(nbr, v) for v in ball))
                distance += 1
            queue = [(start, False, 0, 0), (start, True, 0, 0)]
            for z, second, steps, cost in queue:
                if cost > distance:
                    expected[start] = min(steps, expected.get(start, steps))
                    continue
                if z in route:
                    queue.append((route[z], False, steps+1, cost+1))
                    if not second and z in detours:
                        queue.append((route[z], True, steps+1, cost+2))
        self.assertTrue(expected)
        self.assertEqual(expected, {tuple(z): k for z, k in plan["overflow"]})
        exits = defaultdict(list)
        for z, u, _, _ in entries:
            exits[z].append(u)
        def check():
            return check_arcs("T", {"root_vertex": root}, set(graph[0]), exits, plan, p,
                              True, True, {}, {}, {})
        self.assertEqual(check(), gains)
        plan["overflow"][0][1] += 1
        with self.assertRaises(AssertionError):
            check()

    def test_joint_honeycomb_credit_validation(self):
        cell, types = entrance_types("H")
        root, _, graph = row_graph(cell, types, next(iter(types)), 5, -3, 5)
        entries = list(selectors("H", graph))
        plan = bridge_plan("H", cell, root, graph, entries)
        p = Q(3, 5)
        gains = chain_discounts("H", cell, root, graph, entries, plan, p, {},
                                local_paths={}, joint=True)
        exits = {z: [u] for z, u, _, _ in entries}
        credits = {(tuple(z), tuple(w)): Q(k) for z, w, k in plan["joint"]}
        self.assertTrue(credits)
        def check():
            return check_arcs("H", {"root_vertex": root}, set(graph[0]), exits, plan, p,
                              True, True, {}, {}, credits)
        self.assertEqual(check(), gains)
        credits[next(iter(credits))] = Q(1, 2)
        with self.assertRaises(AssertionError):
            check()

    def test_two_compulsory_steps(self):
        # Check the extrema by enumerating all nonempty increasing events
        # on two first sites and one additional Bernoulli site.
        from itertools import product
        patterns = list(product((0, 1), repeat=3))
        for p in (Q(1, 5), Q(3, 5)):
            a, b = p**2, p**3
            bound = conditioned_pair(p, a, b, -a*b)
            attained = []
            for flags in product((0, 1), repeat=8):
                event = {v for v, flag in zip(patterns, flags, strict=True) if flag}
                if not event or any(not x and not y for x, y, _ in event):
                    continue
                if any(all(x <= y for x, y in zip(u, v, strict=True)) for u in event
                       for v in set(patterns)-event):
                    continue
                weights = {v: p**sum(v)*(1-p)**(3-sum(v)) for v in event}
                # Third variable is the final site of the first path.
                value = sum(prob*(1-(1-x*z)*(1-y*p**2))
                            for (x, y, z), prob in weights.items())
                attained.append(value/sum(weights.values()))
            self.assertEqual(min(attained), bound)

    def test_local_triangular_routes(self):
        cell, types = entrance_types("T", CLUSTER_RULE)
        adj = adjacency(cell)

        def nbr(v):
            o, x, y = v
            return {(b,x+i,y+j) for b,i,j in adj[o]}

        p = Q(2, 5)
        for key in types:
            root, _, graph = row_graph(cell, types, key, 4, -4, 5)
            items = list(selectors("T", graph))
            first = {z: u for z, u, c, _ in items if c is None}
            other = {z: u for z, u, c, _ in items if c is not None}
            plan = bridge_plan("T", cell, root, graph, items)
            before = discounts("T", plan, p)
            after, second = local_discounts("T", cell, root, graph, items, plan, p)
            edges = {tuple(z): tuple(w) for _, (z, w) in plan["paths"]}
            self.assertTrue(plan["detours"] and second)
            for z, path in plan["detours"]:
                z = tuple(z)
                u, w = first[z], edges[z]
                path = list(map(tuple, path))
                self.assertEqual(path[0], w)
                self.assertEqual(other[w], u)
                self.assertNotIn(z, nbr(root))
                self.assertGreater(after[z], before[z])
                self.assertEqual(set(path[1:]), nbr(z)-nbr(u)-{u})
                for i, y in enumerate(path[1:]):
                    self.assertIn(y, nbr(path[i]))
            for z, path in plan["alternate"]:
                z = tuple(z)
                path = list(map(tuple, path))
                self.assertEqual((path[0], path[-1]), (other[z], first[edges[z]]))
                self.assertNotIn(first[z], path)
                self.assertTrue(set(path) <= set(graph[0]))
                self.assertEqual(second[z]*(1+p), p**len(path))
                self.assertTrue(all(y in nbr(x) for x,y in zip(path[:-1], path[1:], strict=True)))

    def test_bridge_incidence_and_conditional_probabilities(self):
        """Count all mask configurations; integrate the independent outside paths."""
        for f, rule in (("H", RULE), ("T", CLUSTER_RULE)):
            cell, types = entrance_types(f, rule)
            adj = adjacency(cell)

            def neighbours(v, adj=adj):
                b, x, y = v
                return {(o, x+dx, y+dy) for o, dx, dy in adj[b]}

            for key in types:
                root, _, graph = row_graph(cell, types, key, 2, -1, 1)
                vertices, _, exits = graph
                first = {}
                for v, sites in exits.items():
                    for z in sites:
                        if z not in first or v[2] > first[z][2]:
                            first[z] = v
                plan = bridge_plan(f, cell, root, graph, selectors(f, graph))
                p = Q(1, 2)
                gains = discounts(f, plan, p)
                self.assertTrue(gains)
                anchors = set(map(tuple, plan["anchors"] or []))
                incoming, outgoing, seen = defaultdict(list), set(), defaultdict(set)
                for a, b in plan["paths"]:
                    a, b = list(map(tuple, a)), list(map(tuple, b))
                    z, w = b[0], b[-1]
                    self.assertEqual((a[0], a[-1]), (first[z], first[w]))
                    self.assertTrue(set(a) <= set(vertices))
                    self.assertFalse(set(b) & set(vertices))
                    self.assertFalse(set(b[:-1]) & neighbours(first[w]))
                    for path in (a, b):
                        for x, y in zip(path[:-1], path[1:], strict=True):
                            self.assertIn(y, neighbours(x))
                    ball = {root}
                    for _ in range(len(b)-2):
                        ball |= set().union(*(neighbours(x) for x in ball))
                    self.assertNotIn(z, ball)
                    if f == "H":
                        self.assertNotEqual(z in anchors, w in anchors)
                        self.assertFalse(seen[z].intersection(b[1:]))
                        seen[z].update(b[1:])
                    else:
                        self.assertGreater(w[2], z[2])
                        self.assertNotIn(w, outgoing)
                        self.assertFalse(incoming[z])
                        self.assertEqual(len(b), 2)
                        outgoing.add(w)
                    incoming[z].append((w, len(b)-1))
                count, saved = defaultdict(int), defaultdict(Q)
                for bits in range(1 << len(vertices)):
                    opened = {v for i, v in enumerate(vertices) if (bits >> i) & 1}
                    if root not in opened:
                        continue
                    reached, queue = {root}, [root]
                    for x in queue:
                        new = (neighbours(x) & opened) - reached
                        reached.update(new)
                        queue.extend(new)
                    for z, paths in incoming.items():
                        if first[z] not in reached:
                            continue
                        count[z] += 1
                        miss = Q(1)
                        for w, length in paths:
                            if first[w] in reached:
                                miss *= 1-p**length
                        saved[z] += (1-miss)/(2 if f == "H" else 1+p)
                self.assertEqual(set(count), set(gains))
                for z in count:
                    self.assertLessEqual(gains[z]*count[z], saved[z])

    def test_path_union_slack(self):
        # Enumerate all A ⊆ B event patterns on a directed path, including
        # endpoints with no incoming or outgoing edge.
        from itertools import product
        for states in product((0, 1, 2), repeat=7):
            a = [x == 2 for x in states]
            b = [x > 0 for x in states]
            charged = sum(x and y for x, y in zip(b[:-1], a[1:], strict=True))
            self.assertGreaterEqual(sum(b)-int(any(a)), charged)

    def test_shift_recomputes_paths_savings_and_source_hashes(self):
        self.run_shift([])
        self.run_shift(["--selector-support"])
        self.run_shift(["--local-overlap"])
        self.run_shift(["--contact-chains"])
        self.run_shift(["--contact-chains", "--tube-shift"])
        self.run_shift(["--next-steps", "--tube-shift"])

    def test_parent_relations_round_trip(self):
        self.run_shift(["--parent-relations", "--tube-shift"])

    def test_local_paths_round_trip(self):
        self.run_shift(["--local-paths", "--tube-shift"])

    def test_joint_contacts_round_trip(self):
        self.run_shift(["--joint-contacts", "--tube-shift"])

    def test_contact_profiles_round_trip(self):
        self.run_shift(["--contact-profiles", "--tube-shift"])

    def test_branch_caps_round_trip(self):
        self.run_shift(["--branch-caps", "--tube-shift"])

    def run_shift(self, options):
        with tempfile.TemporaryDirectory() as d, patch("builtins.print"):
            root = Path(d)
            p, q = Q(1, 5), Q(11, 10)
            cert = root/"bracket.json"
            args = ["test", "--out", str(cert), "--shift-grid", "10000", *options]
            for f, rule in (("H", RULE), ("T", CLUSTER_RULE)):
                profiles = bool({"--contact-profiles", "--branch-caps"} & set(options))
                chains = profiles or bool({"--contact-chains", "--next-steps", "--parent-relations",
                                           "--local-paths", "--joint-contacts"} & set(options))
                mask = (5, -3, 5) if f == "H" and chains else (2, -1, 2)
                if f == "T" and profiles:
                    mask = (3, -2, 4)
                path, tube, cover = (root/(f+s) for s in ("exit", "tube", "cover"))
                certify(f, mask, p, q, [1]*4, 10000, out=path, rule=rule)
                calculate(f, mask, p, 3, 10000, None, tube)
                basic = checked_refinement(path, tube)
                refined = checked_refinement(path, tube, bridges=True)
                self.assertGreaterEqual(refined[2], basic[2])
                self.assertEqual(refined[-1]["remainder"], basic[-1]["remainder"])
                self.assertGreater(min(map(Q, refined[-1]["saved_lower"])), 0)
                cover.write_text("synthetic")
                args.extend(["--bridge", str(path), str(tube), "--cover", str(cover)])

            def synthetic(path, primitive_bounds):
                a = Q(63, 64)
                primitive_bounds[path] = (4, a)
                return path.name[0], 1-p, a if path.name[0] == "H" else a**3

            with patch("site_cover_bracket.checked_cover", side_effect=synthetic):
                with patch("sys.argv", args):
                    main()
                    if profiles:
                        proposals = list(cert.with_suffix(".checkpoints").glob("*.json"))
                        self.assertEqual(len(proposals), 2)
                        with patch("site_exit_tubes.refine", wraps=refine) as calls:
                            main()
                            self.assertEqual(calls.call_count, 2)
                            self.assertTrue(all(c.kwargs["saved"] for c in calls.call_args_list))
                        broken = json.loads(proposals[0].read_bytes())
                        broken["one_step_verified"] = not broken["one_step_verified"]
                        proposals[0].write_text(json.dumps(broken))
                        with self.assertRaisesRegex(ValueError, "cached selector witness mismatch"):
                            main()
                with patch("sys.argv", ["test", "--check", str(cert)]):
                    main()
                    good = cert.read_bytes()
                    saved = json.loads(good)
                    for field in ("g_minus", "g_plus"):
                        sign = saved[field]
                        info = saved["sources"][sign["exit"]]
                        raw, = json.loads(Path(sign["exit"]).read_bytes())["results"].values()
                        rows = [Q(item["weight_upper_num"], raw["scale"]) for item in raw["rows"]]
                        self.assertEqual(row_proof(info["family"], raw, info, rows), Q(info["proof"]["tilt"]))
                        if "--tube-shift" in options:
                            moved = sign["extension"]
                            self.assertEqual(row_proof(info["family"], raw, info, rows, moved), Q(moved["tilt"]))
                        if profiles:
                            bad = json.loads(json.dumps(info))
                            plan = bad["proof"]["bridges"][0]
                            if info["family"] == "H":
                                self.assertTrue(plan["five"])
                                plan["five"][0][-1] ^= 1
                            else:
                                self.assertTrue(plan["fans"])
                                plan["fans"].append(plan["fans"][0])
                            with self.assertRaises(AssertionError):
                                row_proof(info["family"], raw, bad, rows)
                        if "--branch-caps" in options:
                            self.assertTrue(saved["branch_caps"])
                            self.assertEqual(info["proof"]["overlap_rule"], "contact-branch-caps-v1")
                            if info["family"] == "T":
                                bad = json.loads(json.dumps(info))
                                dual = bad["proof"]["parent_dual"]
                                branch = next(item for r in dual for item in r if item[0] == "branch")
                                branch[-1] = 10**40
                                with self.assertRaises(AssertionError):
                                    row_proof("T", raw, bad, rows)
                    if saved.get("parent_relations"):
                        with patch("site_parent_relations.search", side_effect=AssertionError):
                            main()
                    for field in ("g_minus", "g_plus"):
                        changes = ["paths", "saved_lower", "tubes_sha256"]
                        if options:
                            changes.append("selector_witness")
                            if "--tube-shift" in options:
                                changes.extend(["tube", "residual"])
                            else:
                                changes.append("raw_row_upper_num")
                        if chains and field == "g_plus":
                            changes.append("eligible")
                        if saved.get("parent_relations"):
                            changes.append("parent_dual")
                        for change in changes:
                            data = json.loads(good)
                            self.assertIn("extension", data[field])
                            proof = data["sources"][data[field]["exit"]]["proof"]
                            if change == "paths":
                                proof["bridges"][0]["paths"].pop()
                            elif change == "saved_lower":
                                proof[change][0] = "1"
                            elif change == "selector_witness":
                                data[field]["extension"][change]["multiplier"][0] += 1
                            elif change == "raw_row_upper_num":
                                data[field]["extension"][change][0] -= 1
                            elif change == "tube":
                                data[field]["extension"]["tube_transfer"][0]["upper_num"][0] += 1
                            elif change == "residual":
                                data[field]["extension"]["tube_transfer"][0]["remainder_upper_num"] -= 1
                            elif change == "eligible":
                                proof["bridges"][0]["eligible"].pop()
                            elif change == "parent_dual":
                                proof["parent_dual"][0].append(["closed", 0, 0, 0, -1])
                            else:
                                proof[change] = "0"*64
                            cert.write_text(json.dumps(data))
                            with self.assertRaisesRegex(ValueError, "mismatch|invalid or repeated parent relation"):
                                main()


if __name__ == "__main__":
    unittest.main()
