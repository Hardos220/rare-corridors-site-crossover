"""Small source-selection and rejection controls for the H596 comparison."""
import unittest
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import site_h596_certificate as cert
import site_profile_cache as profiles


class ComparisonTests(unittest.TestCase):
    def test_restart_must_extend_old_index(self):
        old = {"jobs": [{"id": 8408}], "rmq_lifts": [{"id": 3103, "path": str(cert.LIFT)}]}
        entry = {"id": 3204, "path": str(cert.PRIMARY), "prefix": str(cert.PREFIX),
                 "prefix_sha256": "e06c6ecec26916a3e2f483291c7089ee2cb991b95987b4db5c3aae3783a6ec49",
                 "snapshot_sha256": "63dd3784ba3b68b74ad3dead9b2e4e7a31e51bdafa2c8c2e385240309f7ccd8e"}
        rows = {"id": 3110, "path": str(cert.ROWS),
                "sha256": "a84f3b95586376d861fdb21c775aac6c4f05a1196187c0c2037f41dcf2ed2d16"}
        new = {**old, "rmq_parent_sha256": cert.window.AUDIT, "rmq_rows": [rows], "rmq_primaries": [entry]}
        self.assertEqual(cert.check_index(old, new), (entry, rows, old["rmq_lifts"][0]))
        for key, val in (("jobs", []), ("rmq_parent_sha256", "0"*64), ("rmq_rows", []),
                         ("rmq_primaries", [{**entry, "snapshot_sha256": "0"*64}]),
                         ("rmq_rows", [{**rows, "id": 3204}]), ("rmq_exits", [])):
            with self.subTest(key=key), self.assertRaises(ValueError):
                cert.check_index(old, {**new, key: val})

    def test_both_engines_and_selected_files(self):
        replay = {"jobs": sorted(set(cert.JOBS)), "quotient_vectors": 8, "tables": 2,
                  "states": 1838608655, "branches": 3677217310, "rows": 16, "selectors": 3088,
                  "priced_sweeps": 2, "priced_rows": 4, "rmq_primaries": [3204],
                  "rmq_lifts": [3103], "rmq_rows": [3110]}
        self.assertEqual(len(replay["jobs"]), 18)
        self.assertTrue({8408, 8380, 8381} <= set(replay["jobs"]))
        self.assertTrue({8346, 8274, 8526}.isdisjoint(replay["jobs"]))
        cert.check_coverage(replay)
        for field in replay:
            with self.subTest(field=field), self.assertRaises(ValueError):
                cert.check_coverage({k: v for k, v in replay.items() if k != field})
        with self.assertRaises(ValueError):
            cert.check_coverage({**replay, "selectors": 3056})

    def test_parent_binds_completed_primary(self):
        sources = {p.as_posix(): {} for p in cert.PROBES}
        sources.update({a.as_posix(): {"proof": {"tubes": b.as_posix()}} for a, b in cert.BRIDGES})
        parent = {"method": "site-plane-crossover-cover-v1", "branch_caps": True, "verified": True,
                  "a_star": {"upper_sources": {"H": cert.PRIMARY.as_posix(),
                                               "T": cert.BRIDGES[-1][0].as_posix()}},
                  "sources": sources}
        cert.check_parent(parent)
        bad = deepcopy(parent)
        bad["a_star"]["upper_sources"]["H"] = cert.PREFIX.as_posix()
        with self.assertRaises(ValueError):
            cert.check_parent(bad)
        sources[cert.PRIMARY.as_posix()]["proof"]["tubes"] = cert.LIFT.as_posix()
        with self.assertRaises(ValueError):
            cert.check_parent(parent)

    def test_no_partial_source_in_parent(self):
        args = cert.parent_args()
        self.assertEqual(args.count("--bridge"), 4)
        self.assertEqual(args.count("--cover"), 8)
        self.assertIn(cert.PRIMARY, args)
        self.assertIn(cert.TUBE, args)
        self.assertNotIn(cert.PREFIX, args)
        self.assertNotIn(cert.ROWS, args)
        self.assertNotIn(cert.LIFT, args)

    def test_target_is_below_first_strict_grid_point(self):
        q = F(43, 40)
        ratio = F(10040001, 10**7)
        lower = (q*(ratio-F(1, 10**7)))**3
        options = SimpleNamespace(occupation=F(11919, 20000), mix=F(97, 100),
                                  start=F(13, 10), via=[lower])
        doc = {"H": {"exit_occupation": "11919/20000", "selector_witness": {"tilt": "13/10"}},
               "T": {"priced_remainder": {"fraction": "97/100"},
                     "intermediate_witnesses": [{"ratio": str(ratio), "tilt": str(q*ratio)}]}}
        cert.check_search(doc, options)
        for targets in ([lower-F(1, 10**10)], [(q*ratio)**3], [lower, lower], [F(13, 10)]):
            options.via = targets
            with self.assertRaises(ValueError):
                cert.check_search(doc, options)

    def test_draft_is_never_marked_verified_on_disk(self):
        with TemporaryDirectory() as root:
            path = Path(root)/"draft.json"
            path.write_bytes(b'{"a":1}')
            self.assertEqual(profiles.proposal(path), {"a": 1, "verified": True})
            self.assertEqual(path.read_bytes(), b'{"a":1}')
            for flag in ("true", "false"):
                path.write_text('{"verified":'+flag+'}', encoding="ascii")
                with self.assertRaises(ValueError):
                    profiles.proposal(path)

    def test_batched_partitions_are_disjoint(self):
        from functools import lru_cache

        from site_contact_profiles import _partitions

        ports = [1, 3, 7]
        test = SimpleNamespace(_partitions=_partitions)

        @lru_cache(None)
        def histogram(kind):
            return {blocks: ((kind, len(blocks), 999),)
                    for blocks in test._partitions(((),), ports) if blocks[0]}

        full = histogram(4)
        groups = list(profiles.batches(test, histogram, ports, 4))
        self.assertEqual(len(groups), 4)
        self.assertEqual(sum(map(len, groups)), len(full))
        self.assertEqual({k: v for g in groups for k, v in g.items()}, full)
        self.assertIs(test._partitions, _partitions)


if __name__ == "__main__":
    unittest.main()
