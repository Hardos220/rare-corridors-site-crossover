"""Controls for the one-sided selector bounds and change of tilt."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from plane_rate_summary import checked_exit
from site_cover_bracket import replay_source
from site_exit_tubes import (SCALE, calculate, checked_refinement, image, plan,
                             row_operators, selector_bounds, validate)
from site_induced_exit import CLUSTER_RULE, RULE, certify, entrance_types, row_graph
from test_site_certify import enumerate_exits


class TubeTests(unittest.TestCase):
    def test_reweight_against_full_mask_configurations(self):
        p, q = Q(1, 5), Q(11, 10)
        mask = (2, -1, 2)
        x = [7, 13, 10, 11]
        weights = [1, 10, 10, 10]
        for f, rule in [("H", RULE), ("T", CLUSTER_RULE)]:
            cell, types = entrance_types(f, rule)
            with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
                out = Path(tmp) / "tubes.json"
                tubes = calculate(f, mask, p, 2, 5000, None, out)
                data = certify(f, mask, p, q, weights, 5000, rule=rule)
                record, = data["results"].values()
                upper = [Q(r["weight_upper_num"], SCALE) for r in record["rows"]]
                kernel, rest = selector_bounds(f, record, tubes, upper)
                self.assertTrue(any(rest))
                factors = {k: w*m for k, w, m in zip(types, weights, x)}
                for ratio in (Q(19, 20), Q(11, 10)):
                    bound = image(row_operators(kernel, rest, ratio), x)
                    for i, key in enumerate(types):
                        root, _, graph = row_graph(cell, types, key, *mask)

                        def priority(z, reached):
                            target = (z[0], max(u[2] for u in reached)-z[2])
                            return Q(factors[target], factors[key])

                        exact = enumerate_exits(graph, root, p, q*ratio, grouped=True,
                                                factors=priority, last_contact=True)
                        self.assertGreaterEqual(bound[i]/x[i], exact)

    def test_resume_and_reject_altered_selectors(self):
        args = ("T", (1, -1, 1), Q(2, 5), 3, 1000)
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            out = Path(tmp) / "lower.json"
            original = calculate(*args, None, out)
            spec, tasks = plan(*args)
            cut = dict(original, complete=False, selectors=original["selectors"][:10])
            out.write_text(json.dumps(cut))
            with self.assertRaisesRegex(ValueError, "incomplete"):
                validate(cut, spec, tasks)
            imported = Path(tmp)/"imported.json"
            self.assertEqual(calculate(*args, None, imported, resume_from=out), original)
            self.assertEqual(json.loads(out.read_bytes()), cut)
            self.assertEqual(calculate(*args, None, out), original)
            with patch("site_exit_tubes.connection_sum", side_effect=AssertionError):
                self.assertEqual(calculate(*args, None, out), original)
            for key, val in [("p", "1/5"), ("geometry_sha256", "x"),
                             ("frontier_pruning", "nc"), ("width", 2)]:
                with self.subTest(key=key), self.assertRaises(ValueError):
                    validate(dict(original, **{key: val}), spec, tasks)
            for key, val in [("num", -1), ("parent", []), ("site", []), ("target", [])]:
                bad = json.loads(out.read_bytes())
                bad["selectors"][0][key] = val
                with self.subTest(key=key), self.assertRaises(ValueError):
                    validate(bad, spec, tasks)

    @unittest.skipUnless(os.getenv("SITE_PAIR_EXE"), "optional shared-partition backend")
    def test_directed_tube_replay_and_failed_original(self):
        exe = Path(os.environ["SITE_PAIR_EXE"])
        p, q, mask = Q(1, 5), Q(11, 10), (2, -1, 2)
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            root = Path(tmp)
            path, out = root/"rows.json", root/"tubes.json"
            certify("T", mask, p, q, [1, 10, 10, 10], 10000, exe, path,
                    rule=CLUSTER_RULE, pair_masses=True)
            with self.assertRaises(ValueError):
                checked_exit(path)
            tubes = calculate("T", mask, p, 4, 10000, exe, out)
            f, occ, tilt, scale, proof = checked_refinement(path, out)
            self.assertEqual((f, occ, scale), ("T", p, 3))
            self.assertGreater(tilt, q)
            self.assertLess(max(map(Q, proof["row_upper"])), 1)
            self.assertFalse(proof["one_step_verified"])
            source = dict(kind="reweighted", proof=proof, sha256="control")
            replay_source(path, source, root/"replay", exe)
            next(t for t in tubes["selectors"] if t["num"])["num"] += 1
            out.write_text(json.dumps(tubes))
            with self.assertRaisesRegex(ValueError, "recomputed tube"):
                replay_source(path, source, root/"replay", exe)


if __name__ == "__main__":
    unittest.main()
