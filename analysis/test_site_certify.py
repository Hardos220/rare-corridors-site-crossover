import unittest
from fractions import Fraction
from pathlib import Path
import json
import hashlib
import os
import struct
import tempfile
import sys
from unittest.mock import patch

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "run"))

from site_strip_certify import (
    SCALE, Preempted, StateLimit, aligned_graph, box_graph, bulged_box_graph,
    connection_sum, exit_test, point_test, triangular_primitive)
from site_induced_exit import (CLUSTER_RULE, certify, entrance_types, row_graph,
                               path_lower_row, two_step_bounds)
from strip_decay import honeycomb


def enumerate_exits(graph, root, p, q, *, grouped=False, factors=None, last_contact=False):
    """Independent enumeration by open subset and graph search."""
    vertices, edges, exits = graph
    neighbours = {v: set() for v in vertices}
    parents = {}
    for u, v in edges:
        neighbours[u].add(v)
        neighbours[v].add(u)
    for u, targets in exits.items():
        for z in targets:
            parents.setdefault(z, set()).add(u)
    result = Fraction(0)
    for bits in range(1 << len(vertices)):
        opened = {v for i, v in enumerate(vertices) if bits & (1 << i)}
        if root not in opened:
            continue
        seen, pending = {root}, [root]
        while pending:
            v = pending.pop()
            new = (neighbours[v] & opened) - seen
            seen.update(new)
            pending.extend(new)
        weight = 0
        for z, sites in parents.items():
            count = len(sites & seen)
            if not count:
                continue
            factor = factors(z, sites & seen if last_contact else sites) if factors else 1
            weight += (1 if grouped else count) * q**z[2] * factor
        result += weight * p**len(opened) * (1-p)**(len(vertices)-len(opened))
    return result


class SiteCertificateTests(unittest.TestCase):
    def assertOutward(self, num, exact):
        bound = Fraction(num, SCALE)
        self.assertGreaterEqual(bound, exact)
        self.assertLess(bound - exact, Fraction(1, 10**10))

    def test_point_bound_matches_one_dimensional_enumeration(self):
        result = point_test(honeycomb(), 0, 1, Fraction(3, 5), 10_000)
        probability = Fraction(result["probability_lower_num"], result["scale"])
        # The direct three-site path gives 27/125; outward rounding may make
        # the stored lower bound infinitesimally smaller.
        self.assertGreater(probability, Fraction(1, 5))
        self.assertLess(probability, Fraction(1, 4))

    def check_chain_and_roots(self, backend):
        chain = (1, [(0, 0, 0, 1)])
        result = exit_test(chain, 0, 0, 0, Fraction(1, 2), Fraction(3), 100,
                           backend=backend)
        # The v1 sum 5/6 would imply the false log(3) <= log(2).
        self.assertFalse(result["verified"])
        self.assertOutward(result["orbits"][0]["weight_upper_num"], Fraction(5, 3))
        p, q = Fraction(3, 5), Fraction(11, 10)
        result = exit_test(honeycomb(), 0, -1, 1, p, q, 10_000, backend=backend)
        nums = []
        for orbit, row in enumerate(result["orbits"]):
            root = (orbit, 0, 0)
            self.assertEqual(row["root_vertex"], list(root))
            graph = box_graph(honeycomb(), 0, -1, 1, root)
            nums.append(row["weight_upper_num"])
            self.assertOutward(nums[-1], enumerate_exits(graph, root, p, q))
        self.assertEqual(len(nums), 2)
        self.assertNotEqual(*nums)

    def test_python_chain_and_roots(self):
        self.check_chain_and_roots(None)

    def test_numba_packed_frontier_cannot_wrap(self):
        with self.assertRaisesRegex(StateLimit, "12 packed labels"):
            exit_test(triangular_primitive(), 3, -8, 10, Fraction(3, 8),
                      Fraction(9, 8), 10_000, backend="numba")

    @unittest.skipUnless(os.getenv("SITE_TEST_NUMBA"), "optional Numba test")
    def test_numba_chain_and_roots(self):
        self.check_chain_and_roots("numba")

    def check_grouped_exits(self, backend):
        cell, p, q = triangular_primitive(), Fraction(3, 8), Fraction(9, 8)
        root = (0, 0, 0)
        graph = aligned_graph(cell, 1, -1, 1, root)
        self.assertEqual(len(graph[0]), 7)
        exact = enumerate_exits(graph, root, p, q, grouped=True)
        self.assertLess(exact, enumerate_exits(graph, root, p, q))
        result = exit_test(cell, 1, -1, 1, p, q, 1000, backend=backend, aligned=True)
        self.assertOutward(result["orbits"][0]["weight_upper_num"], exact)

        for family, factors in (("H", [11, 10, 9, 8]), ("T", [12, 10, 7])):
            factors = list(map(Fraction, factors))
            data = certify(family, (1, -1, 1), p, q, factors, 1000, backend)
            cell, types = entrance_types(family)
            self.assertEqual(sum(map(len, types.values())), 6)
            rows = next(iter(data["results"].values()))["rows"]
            self.assertEqual(len(rows), len(factors))
            for i, k in enumerate(types):
                root, blocked, graph = row_graph(cell, types, k, 1, -1, 1)
                self.assertFalse(blocked.intersection(graph[0]))
                self.assertFalse(blocked.intersection(z for zs in graph[2].values() for z in zs))

                def multiplier(z, sites):
                    o, x, y = z
                    return min(factors[j] for j, (b, dy) in enumerate(types)
                               if o == b and any(
                                   sites <= {(a, u+x, v+y) for a, u, v in pair}
                                   for pair in types[(b, dy)])) / factors[i]

                exact = enumerate_exits(graph, root, p, q, grouped=True, factors=multiplier)
                self.assertOutward(rows[i]["weight_upper_num"], exact)

    def test_grouped_and_induced_against_enumeration(self):
        self.check_grouped_exits(None)

    def check_last_contact(self, backend, *, pair_masses=False, cliques=False):
        p, q = Fraction(2, 5), Fraction(21, 20)
        weights = [120, 110, 90, 80]
        cell, types = entrance_types("T", CLUSTER_RULE)
        self.assertEqual(list(types), [(0, -2), (0, -1), (0, 1), (0, 2)])
        for mask in ((1, -1, 1), (2, -1, 2)):
            data = certify("T", mask, p, q, weights, 10000, backend, rule=CLUSTER_RULE,
                           pair_masses=pair_masses, cliques=cliques)
            rows = next(iter(data["results"].values()))["rows"]
            by_height = {k[1]: Fraction(w) for k, w in zip(types, weights)}
            for key, row in zip(types, rows):
                root, blocked, graph = row_graph(cell, types, key, *mask)
                self.assertEqual(len(blocked), 6)
                self.assertTrue(set(blocked).isdisjoint(graph[0]))

                def priority(z, reached):
                    # On the triangular mask the first reached parent in
                    # the reverse sweep is the one of greatest height.
                    return by_height[max(u[2] for u in reached) - z[2]] / by_height[key[1]]

                exact = enumerate_exits(graph, root, p, q, grouped=True,
                                        factors=priority, last_contact=True)
                self.assertOutward(row["weight_upper_num"], exact)

    def test_last_contact_by_cluster_enumeration(self):
        self.check_last_contact(None)

    def test_two_step_path_bounds_against_exact_matrix(self):
        # Intentionally give the first type too little weight for the
        # one-step test. Compute each entry independently by open subsets.
        p, q = Fraction(1, 5), Fraction(11, 10)
        mask = (2, -1, 2)
        cell, types = entrance_types("T", CLUSTER_RULE)
        weights = dict(zip(types, map(Fraction, (1, 10, 10, 10))))
        matrix, lower = [], []
        for k in types:
            root, _, graph = row_graph(cell, types, k, *mask)
            lower.append(path_lower_row(root, graph, p, q, weights, k))
            row = []
            for j in types:
                def selector(z, reached):
                    height = max(u[2] for u in reached) - z[2]
                    return weights[j]/weights[k] if j[1] == height else 0

                row.append(enumerate_exits(graph, root, p, q, grouped=True,
                                           factors=selector, last_contact=True))
            matrix.append(row)
            for l, entry in zip(lower[-1], row):
                self.assertLessEqual(0, l)
                self.assertLessEqual(l, entry)
        rows = list(map(sum, matrix))
        self.assertGreater(max(rows), 1)
        bounds = two_step_bounds(rows, lower)
        for row, upper in zip(matrix, bounds):
            self.assertLessEqual(sum(x*r for x, r in zip(row, rows)), upper)
            self.assertLess(upper, 1)
        for bad in (lower[:3], [[-1]*4]*4, [[1]*4]*4):
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                two_step_bounds(rows, bad)

    @unittest.skipUnless(os.getenv("SITE_PAIR_EXE"), "optional shared-partition backend")
    def test_pair_masses_against_subsets_and_packed_sweep(self):
        exe = Path(os.environ["SITE_PAIR_EXE"])
        self.check_last_contact(exe, pair_masses=True)
        p, q = Fraction(3, 5), Fraction(6, 5)
        # The terminal can be selected before, at, or after the root.
        # An independent weight at every site tests all three in one pass.
        for o in range(2):
            root = (o, 0, 0)
            vs, es, _ = aligned_graph(honeycomb(), 1, -1, 1, root)
            weights = {u: q**u[2] for u in vs}
            exact = enumerate_exits((vs, es, {u: [u] for u in vs}), root, p, q)
            for coordinate in (1, 2):
                num, _ = connection_sum(vs, es, weights, p, upper=True, max_states=5000,
                                        root=root, coordinate=coordinate, backend=exe,
                                        pair_masses=True)
                self.assertOutward(num, exact)
        for family, mask, rule in [("H", (5, -4, 4), {}), ("T", (4, -3, 4),
                                                           dict(rule=CLUSTER_RULE))]:
            args = (family, mask, p, q, [12, 11, 9, 8], 50000, exe)
            with tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "test.json"
                fast, = certify(*args, out=out, pair_masses=True, **rule)["results"].values()
                with self.assertRaisesRegex(ValueError, "different calculation"):
                    certify(*args, out=out, **rule)
                original, = certify(*args, **rule)["results"].values()
                for a, b in zip(fast["rows"], original["rows"]):
                    self.assertEqual(a["entrance"], b["entrance"])
                    self.assertAlmostEqual(a["weight_upper_num"]/SCALE,
                                           b["weight_upper_num"]/SCALE, places=9)

    @unittest.skipUnless(os.getenv("SITE_PAIR_EXE"), "optional shared-partition backend")
    def test_pair_restart_before_and_after_root(self):
        self.check_restart(Path(os.environ["SITE_PAIR_EXE"]), False)

    def check_restart(self, exe, cliques):
        vs = [(0, 0, i) for i in range(5)]
        es = list(zip(vs, vs[1:]))
        p = Fraction(3, 5)
        for root in (vs[0], vs[3]):
            with tempfile.TemporaryDirectory() as tmp:
                directory = Path(tmp)
                # The first progress write makes the stop file visible
                # exactly one step into the sweep, with a nonempty cut.
                stop = str(directory / "progress")
                kw = dict(upper=True, max_states=1000, root=root, backend=exe,
                          pair_masses=True, cliques=cliques, coordinate=2)
                args = vs, es, {u: Fraction(1) for u in vs}, p
                with patch.dict(os.environ, RMQ_STOP_FILE=stop, RMQ_PROGRESS_FILE=stop):
                    with self.assertRaises(Preempted):
                        connection_sum(*args, **kw, checkpoint_path=directory/"sum.json")
                self.assertTrue(list(directory.glob("*.sweep")))
                resumed = connection_sum(*args, **kw, checkpoint_path=directory/"sum.json")
                self.assertEqual(resumed, connection_sum(*args, **kw))
                self.assertOutward(resumed[0], sum(p**(1+abs(v[2]-root[2])) for v in vs))
                with self.assertRaises(StateLimit):
                    connection_sum(*args, **{**kw, "max_states": 1, "root": vs[-1]})

    @unittest.skipUnless(os.getenv("SITE_CLIQUE_EXE"), "optional clique backend")
    def test_raised_cap_import_preserves_prefix_and_mid_row_sweep(self):
        exe = Path(os.environ["SITE_CLIQUE_EXE"])
        args = ("T", (4, -5, 9), Fraction(401, 1000), Fraction(1067, 1000),
                [125, 112, 87, 75])
        kw = dict(rule=CLUSTER_RULE, pair_masses=True, cliques=True, backend=exe)
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            seed = folder/"seed.json"
            with self.assertRaisesRegex(StateLimit, "step"):
                certify(*args, 10000, **kw, out=seed)
            data = json.loads(seed.read_bytes())
            prefix, = data["results"].values()
            self.assertFalse(prefix["complete"])
            self.assertEqual(len(prefix["rows"]), 2)
            sweep, = (folder/"seed.json.checkpoints").glob("*.row2.*.sweep")
            raw = sweep.read_bytes()
            header, step, _, blocks = struct.unpack_from("<4Q", raw)
            self.assertGreater(step, 0)
            self.assertTrue(header >> 63)
            reference = certify(*args, 50000, **kw)
            sha = hashlib.sha256(seed.read_bytes()).hexdigest()
            new = folder/"new.json"
            for digests in (("0"*64, "0"*64), (sha, "0"*64)):
                with self.assertRaisesRegex(ValueError, "digest mismatch"):
                    certify(*args, 50000, **kw, out=new, resume_from=seed,
                            resume_digests=digests)
            self.assertFalse(new.exists())
            self.assertFalse(list(folder.glob("new.json.checkpoints/*.sweep")))
            # Reconstruct the legacy dense payload from the exact slot indices.
            pos = 40+20*blocks
            dense = bytearray(raw[:pos])
            struct.pack_into("<Q", dense, 0, header ^ (1 << 63))
            for i in range(blocks):
                k, = struct.unpack_from("<I", raw, 40+20*i+16)
                count, = struct.unpack_from("<H", raw, pos)
                pos += 2
                values = [0.] * (k*(k+1)//2)
                for _ in range(count):
                    j, value = struct.unpack_from("<Hd", raw, pos)
                    values[j] = value
                    pos += 10
                dense.extend(struct.pack(f"<{len(values)}d", *values))
            self.assertEqual(pos, len(raw))
            for name, payload in (("sparse", raw), ("dense", dense)):
                sweep.write_bytes(payload)
                dest = folder/(name+".json")
                digests = sha, hashlib.sha256(payload).hexdigest()
                rebuilt = certify(*args, 50000, **kw, out=dest, resume_from=seed,
                                  resume_digests=digests)
                self.assertEqual(rebuilt, reference)
                self.assertEqual(sweep.read_bytes(), payload)
                imported, = (folder/(dest.name+".checkpoints")).glob("*.sweep")
                self.assertNotEqual(imported.name, sweep.name)
            with self.assertRaisesRegex(ValueError, "incompatible source"):
                certify(*args, 9000, **kw, out=new, resume_from=seed)
            prefix["rows"].reverse()
            seed.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "invalid or unverified"):
                certify(*args, 50000, **kw, out=new, resume_from=seed)

    @unittest.skipUnless(os.getenv("SITE_CLIQUE_EXE"), "optional clique backend")
    def test_clique_cut_tags_queries_and_restart(self):
        from random import Random
        exe = Path(os.environ["SITE_CLIQUE_EXE"])
        self.check_restart(exe, True)
        self.check_last_contact(exe, pair_masses=True, cliques=True)
        # General cuts, including sites with two non-adjacent future
        # neighbours and tags that merge on their last incident edge.
        p, q = Fraction(5, 11), Fraction(7, 6)
        rng = Random(1219)
        vs = [(0, 0, i) for i in range(8)]
        weights = {u: q**u[2] for u in vs}
        for case in range(18):
            es = [(u, v) for u in vs for v in vs if u < v and rng.randrange(3) == 0]
            root = vs[case % len(vs)]
            exact = enumerate_exits((vs, es, {u: [u] for u in vs}), root, p, q)
            num, _ = connection_sum(vs, es, weights, p, root=root, coordinate=2,
                                    upper=True, max_states=10000, backend=exe,
                                    pair_masses=True, cliques=True)
            self.assertOutward(num, exact)
        for family, mask, kw in [("H", (6, -3, 4), {}),
                                 ("T", (5, -4, 4), dict(rule=CLUSTER_RULE))]:
            args = (family, mask, p, q, [124, 112, 88, 76], 100000, exe)
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)/"rows.json"
                fast, = certify(*args, **kw, out=path, pair_masses=True,
                                cliques=True)["results"].values()
                with self.assertRaisesRegex(ValueError, "different calculation"):
                    certify(*args, **kw, out=path, pair_masses=True)
                ref, = certify(*args, **kw, pair_masses=True)["results"].values()
                for a, b in zip(fast["rows"], ref["rows"]):
                    self.assertAlmostEqual(a["weight_upper_num"]/SCALE,
                                           b["weight_upper_num"]/SCALE, places=9)

    @unittest.skipUnless(os.getenv("SITE_FRONTIER_EXE"), "optional packed backend")
    def test_cpp_exhaustive_and_resume(self):
        backend = Path(os.environ["SITE_FRONTIER_EXE"])
        self.check_chain_and_roots(backend)
        self.check_grouped_exits(backend)
        self.check_last_contact(backend)
        with tempfile.TemporaryDirectory() as tmp:
            stop = Path(tmp) / "stop"
            stop.touch()
            args = (triangular_primitive(), 2, -2, 2, Fraction(3, 8), Fraction(9, 8), 1000)
            kw = dict(aligned=True, backend=backend, checkpoint_dir=Path(tmp),
                      checkpoint_prefix="resume")
            with patch.dict(os.environ, RMQ_STOP_FILE=str(stop)):
                with self.assertRaises(Preempted):
                    exit_test(*args, **kw)
            self.assertTrue(list(Path(tmp).glob("*.sweep")))
            resumed = exit_test(*args, **kw)
            self.assertEqual(resumed, exit_test(*args, backend=backend, aligned=True))

    def test_stale_orbits_are_recomputed(self):
        with tempfile.TemporaryDirectory() as tmp:
            args = (honeycomb(), 0, -1, 1, Fraction(3, 5), Fraction(11, 10), 1000)
            kw = dict(checkpoint_dir=Path(tmp), checkpoint_prefix="same")
            result = exit_test(*args, **kw)
            old = dict(result["orbits"][0], checkpoint_version=1, weight_upper_num=1)
            (Path(tmp) / "same.orbit0.json").write_text(json.dumps(old))
            seen = []
            resumed = exit_test(*args, **kw, completed_records=[old], on_record=seen.append)
            self.assertEqual(result, resumed)
            self.assertEqual([r["root_orbit"] for r in seen], [0])
            seen.clear()
            exit_test(*args[:4], Fraction(1, 2), *args[5:], **kw,
                      completed_records=result["orbits"], on_record=seen.append)
            self.assertEqual(len(seen), 2)

    def test_exit_orbit_checkpoints_resume_independently(self):
        with tempfile.TemporaryDirectory() as tmp:
            seen = []
            first = exit_test(
                honeycomb(), 0, -1, 1, Fraction(3, 5), Fraction(11, 10),
                10_000, workers=2, checkpoint_dir=Path(tmp),
                checkpoint_prefix="smoke", on_record=seen.append)
            self.assertEqual(sorted(seen_orbit["root_orbit"] for seen_orbit in seen),
                             [0, 1])
            self.assertEqual(len(list(Path(tmp).glob("smoke.orbit*.json"))), 2)

            resumed = []
            second = exit_test(
                honeycomb(), 0, -1, 1, Fraction(3, 5), Fraction(11, 10),
                10_000, workers=2, checkpoint_dir=Path(tmp),
                checkpoint_prefix="smoke", on_record=resumed.append)
            self.assertEqual(resumed, [])
            self.assertEqual(first["orbits"], second["orbits"])

    def test_bulged_mask_is_finite_and_contains_the_root(self):
        cell = honeycomb()
        ordinary, _, _ = box_graph(cell, 0, -2, 2)
        bulged, _, exits = bulged_box_graph(
            cell, 0, 1, -1, 1, -2, 2)
        self.assertGreater(len(bulged), len(ordinary))
        self.assertIn((0, 0, 0), bulged)
        self.assertTrue(all(
            -1 <= vertex[1] <= 1
            for vertex in bulged if -1 <= vertex[2] <= 1))
        self.assertTrue(all(
            vertex[1] == 0
            for vertex in bulged if not (-1 <= vertex[2] <= 1)))
        self.assertTrue(exits)


if __name__ == "__main__":
    unittest.main()
