import io
import json
import os
import subprocess
import tempfile
import unittest
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
from random import Random
from unittest.mock import patch

from site_exit_replay import (GRID, PREDECESSORS, mask_graph, protocol, replay,
                              run_sweep, tasks)
from site_exit_tubes import calculate, selectors
from site_induced_exit import CLUSTER_RULE, RULE, certify, entrance_types, row_graph
from site_replay_audit import check_cover_item, coverage
from test_site_certify import enumerate_exits


class ExitReplayTests(unittest.TestCase):
    def test_audit_requires_both_collatz_checks_and_all_sources(self):
        src = Path("T4.json")
        record = dict(method="site-transverse-cover-v1", family="T", width=4, p="2/5",
                      macroscopic_B_per_period="1/3", frontier_pruning="none",
                      geometry_sha256="af"*32, states=7, total_states=31,
                      rho_lower_hex=0.5.hex(), rho_upper_hex=0.75.hex())
        item = dict(method="site-integer-cover-replay-v1", verified=True, family="T",
                    width=4, occupation="2/5", geometry_sha256="af"*32, states=7,
                    total_states=31, branches=62, source=src.name, table_sha256="bf"*32,
                    grid=2**62, min_cross_product_slack=[0, 1], rho_lower_per_B="1/8")
        check_cover_item(item, src, record)
        for change in [dict(min_cross_product_slack=[1]), dict(min_cross_product_slack=[1, -1]),
                       dict(branches=61), dict(occupation="3/5"), dict(rho_lower_per_B="1/2"),
                       dict(geometry_sha256="01"*32), dict(verified=False)]:
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, "quotient replay"):
                check_cover_item({**item, **change}, src, record)
        with tempfile.TemporaryDirectory() as tmp:
            cert, index = Path(tmp)/"cert", Path(tmp)/"index"
            cert.write_text(json.dumps(dict(method="site-plane-crossover-cover-v1", verified=True,
                                            sources={"T4.json": dict(kind="cover", sha256="aa")})))
            index.write_text(json.dumps(dict(method="site-cover-and-exit-audit", jobs=[
                dict(id=1, state="TIMEOUT", exit_code=0, files=[dict(path="T4.json", sha256="aa")])])))
            with self.assertRaisesRegex(ValueError, "no completed job"):
                coverage(cert, index, [])

    def test_plane_incidences_and_order(self):
        for family, mask in (("H", (13, -11, 21)), ("T", (9, -10, 15)),
                             ("T", (10, -10, 18)), ("H", (15, -11, 24))):
            cell, types = entrance_types(family, CLUSTER_RULE if family == "T" else RULE)
            for k in types:
                root, bad, adj, entries = mask_graph(family, mask, k)
                start, forbidden, graph = row_graph(cell, types, k, *mask)
                self.assertEqual((root, bad, set(adj)), (start, forbidden, set(graph[0])))
                self.assertEqual({(u, v) for u in adj for v in adj[u] if u < v}, set(graph[1]))
                self.assertEqual(entries, {(z, u): (c, t) for z, u, c, t in selectors(family, graph)})
                charges = defaultdict(list)
                for (_, u), (closed, _) in entries.items():
                    charges[u].append((closed, Q(1)))
                protocol(adj, sorted(adj, key=lambda v: (-v[2], -v[1], -v[0])),
                         root, charges, Q(1, 2), 1000, True)

    @unittest.skipUnless(os.getenv("SITE_EXIT_REPLAY_EXE"), "optional integer exit checker")
    def test_mark_placement_and_outward_integers(self):
        exe = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
        rng = Random(1219)
        p, q = Q(3, 7), Q(7, 5)
        for case in range(20):
            vertices = [(0, 0, i) for i in range(8)]
            edges = [(v, w) for v in vertices for w in vertices if v < w and rng.randrange(3) == 0]
            root = vertices[case % 8]
            adj = {v: set() for v in vertices}
            for v, w in edges:
                adj[v].add(w)
                adj[w].add(v)
            exact = enumerate_exits((vertices, edges, {v: [v] for v in vertices}), root, p, q)
            rng.shuffle(vertices)
            charges = {v: [(None, q**v[2])] for v in vertices}
            lo, hi = [run_sweep(protocol(adj, vertices, root, charges, p, 10000, up), exe)[0]
                      for up in (False, True)]
            self.assertLessEqual(lo, exact*GRID)
            self.assertLessEqual(exact*GRID, hi)
            self.assertLess(hi-lo, GRID//10**16)

    @unittest.skipUnless(os.getenv("SITE_EXIT_REPLAY_EXE"), "optional integer exit checker")
    def test_conditional_charges_and_resume(self):
        exe = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
        p, q = Q(2, 5), Q(8, 7)
        factors = dict(zip(PREDECESSORS["T"], [Q(127), Q(116), Q(88), Q(75)], strict=True))
        for i, key in enumerate(factors):
            root, _, adj, entries = mask_graph("T", (2, -1, 2), key)
            charges, exits = defaultdict(list), defaultdict(list)
            for (z, u), (closed, target) in entries.items():
                charges[u].append((closed, q**z[2]*factors[target]/factors[key]))
                exits[u].append(z)
            graph = list(adj), [(u, v) for u in adj for v in adj[u] if u < v], exits
            exact = enumerate_exits(
                graph, root, p, q, grouped=True, last_contact=True,
                factors=lambda z, reached, key=key: factors[0, max(v[2] for v in reached)-z[2]]/factors[key])
            order = sorted(adj, key=lambda v: (-v[2], -v[1], -v[0]))
            inp = protocol(adj, order, root, charges, p, 10000, True)
            num, peak = run_sweep(inp, exe)
            self.assertGreaterEqual(num, exact*GRID)
            self.assertLess(num-exact*GRID, GRID//10**16)
            with tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                stop = str(work/"stop")
                with patch.dict(os.environ, RMQ_PROGRESS_FILE=stop, RMQ_STOP_FILE=stop):
                    with self.assertRaises(InterruptedError):
                        run_sweep(inp, exe, work)
                self.assertEqual(run_sweep(inp, exe, work), (num, peak))
                if not i:
                    path, = work.glob("*.bin")
                    path.write_bytes(path.read_bytes()[:-1])
                    with self.assertRaises(subprocess.CalledProcessError):
                        run_sweep(inp, exe, work)

    @unittest.skipUnless(os.getenv("SITE_EXIT_REPLAY_EXE") and os.getenv("SITE_CLIQUE_EXE"),
                         "optional C++ checker and pair compiler")
    def test_replay_and_reject_changed_bounds(self):
        from hashlib import sha256
        from site_reuse_exit_rows import seed
        exe = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
        producer = Path(os.environ["SITE_CLIQUE_EXE"])
        for family, rule in (("H", RULE), ("T", CLUSTER_RULE)):
            with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
                path, tubes, report = (Path(tmp)/name for name in ("exit.json", "tubes.json", "report.json"))
                mask, p = (2, -1, 2), Q(3, 5)
                ex = certify(family, mask, p, Q(11, 10), [12, 11, 9, 8], 10000, producer, path,
                             rule=rule, pair_masses=True, cliques=True)
                t = calculate(family, mask, p, 3, 10000, producer, tubes)
                expected = replay(path, tubes, exe, report, 10000)
                self.assertEqual(len(expected["checks"]), 4+len(t["selectors"]))
                self.assertEqual(replay(path, tubes, None, report, 10000, check=True), expected)
                saved = json.loads(report.read_bytes())
                saved["checks"] = saved["checks"][:-1]
                saved["complete"] = False
                report.write_text(json.dumps(saved))
                with self.assertRaisesRegex(ValueError, "incomplete"):
                    replay(path, tubes, None, report, 10000, check=True)
                self.assertEqual(replay(path, tubes, exe, report, 10000), expected)
                wider, reused = Path(tmp)/"wider.json", Path(tmp)/"reused.json"
                calculate(family, mask, p, 4, 10000, producer, wider)
                digest = sha256(report.read_bytes()).hexdigest()
                with self.assertRaisesRegex(ValueError, "digest mismatch"):
                    seed(path, tubes, report, "0"*64, wider, reused, 10000)
                prefix = seed(path, tubes, report, digest, wider, reused, 10000)
                self.assertEqual(prefix["checks"], expected["checks"][:4])
                self.assertFalse(prefix["complete"])
                result = replay(path, wider, exe, reused, 10000)
                self.assertEqual(result, replay(path, wider, exe, Path(tmp)/"fresh.json", 10000))
                seed(path, tubes, report, digest, wider, reused, 10000)
                result["checks"][0]["num"] += 1
                reused.write_text(json.dumps(result))
                with self.assertRaisesRegex(ValueError, "different replay prefix"):
                    seed(path, tubes, report, digest, wider, reused, 10000)
                expected["checks"][0]["num"] += 1
                report.write_text(json.dumps(expected))
                with self.assertRaisesRegex(ValueError, "incompatible"):
                    replay(path, tubes, None, report, 10000, check=True)
                t["selectors"].pop()
                with self.assertRaisesRegex(ValueError, "missing selector"):
                    list(tasks(ex, t, 10000))


if __name__ == "__main__":
    unittest.main()
