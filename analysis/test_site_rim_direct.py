"""Two transfer orders on a small H mask with all inner-face profile types."""
import io
import json
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
from unittest.mock import patch

import site_price_transfer as transfer
import site_priced_exit as old
import site_rim_direct as direct
from site_exit_bridges import bridge_plan, chain_discounts
from site_exit_tubes import selectors
from site_induced_exit import entrance_types, row_graph


def trivial_plan():
    """Pay for every profiled contact in full, with no sampled data or LP."""
    mask = [8, -7, 10]
    p = Q(3, 5)
    cell, types = entrance_types("H")
    envelope, tables = {}, {}
    for i, key in enumerate(types):
        root, _, graph = row_graph(cell, types, key, *mask)
        entries = list(selectors("H", graph))
        where = {z: (k, list(types).index(t)) for k, (z, _, _, t) in enumerate(entries)}
        plan = bridge_plan("H", cell, root, graph, entries)
        chain_discounts("H", cell, root, graph, entries, plan, p, {}, local_paths={},
                        joint=True, profiles=True)
        for z, _, _, d, _ in plan["five"]:
            k, j = where[tuple(z)]
            kind = f"{d+2}:{j}"
            if kind not in tables:
                tables[kind] = [[10**10, 0, 0, 0, 0] for _ in range({1: 553, 2: 2838}[d])]
            envelope[f"{kind}:{i}:{k}"] = [0, 0, 100, 0, 0]
    return {"method": direct.PLAN, "family": "H", "p": str(p), "mask": mask, "tilt": "101/100",
            "weights": ["1"]*4, "multiplier": [100]*4, "parent_dual": [[] for _ in range(4)],
            "tables": tables, "envelope": envelope}


class DirectRimTests(unittest.TestCase):
    def test_rejects_extra_probability_inputs_and_corrupt_prices(self):
        proposal = trivial_plan()
        self.assertEqual(set(proposal["tables"]), {"3:1", "3:2", "4:0", "4:3"})
        with self.assertRaisesRegex(ValueError, "invalid direct rim plan"):
            direct.reconstruct(dict(proposal, indicators=[0]*4))
        name = next(iter(proposal["envelope"]))
        proposal["envelope"][name][2] -= 1
        with self.assertRaisesRegex(ValueError, "unpaid reach"):
            direct.reconstruct(proposal)
        proposal["tables"][name[:3]][0][0] = 0
        with self.assertRaisesRegex(ValueError, "insufficient wiring"):
            direct.reconstruct(proposal)

    @unittest.skipUnless(os.getenv("SITE_CLIQUE_EXE") and os.getenv("SITE_EXIT_REPLAY_EXE"),
                         "compiled pair and integer backends")
    def test_paired_sweeps_restart_and_joint_verification(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            d = Path(tmp)
            plan = trivial_plan()
            with patch("site_rim_bound.solve", side_effect=AssertionError):
                jobs = direct.reconstruct(plan)
            self.assertEqual(len(jobs), 4)
            groups = []
            second = {"method": old.PLAN, "family": "T", "p": "2/5", "mask": [5, -4, 8],
                      "tilt": "101/100", "weights": ["1"]*4, "multiplier": [100]*4,
                      "parent_dual": [[] for _ in range(4)]}
            for spec, module in [(plan, direct), (second, old)]:
                files = [d/(spec["family"]+s+".json") for s in ("", "_a", "_b")]
                groups.append(files)
                old.save(files[0], spec)
                for path, engine, code in [(files[1], "pair", "SITE_CLIQUE_EXE"),
                                           (files[2], "integer", "SITE_EXIT_REPLAY_EXE")]:
                    kwargs = {"jobs": jobs} if module is direct else {}
                    run = module.sweep(files[0], path, engine, 1000000, Path(os.environ[code]), **kwargs)
                    self.assertTrue(run["verified"], [v["upper_num"]/run["scale"] for v in run["rows"]])
                    self.assertEqual(run, module.checked(files[0], path, **kwargs))
                    if module is direct:
                        partial = dict(run, rows=run["rows"][:2], complete=False, verified=False)
                        path.write_text(json.dumps(partial))
                        with self.assertRaisesRegex(ValueError, "missing direct rim rows"):
                            module.checked(files[0], path, **kwargs)
                        self.assertEqual(module.sweep(files[0], path, engine, 1000000,
                                                      Path(os.environ[code]), **kwargs), run)
                        partial["rows"][0]["upper_num"] += 1
                        path.write_text(json.dumps(partial))
                        with self.assertRaisesRegex(ValueError, "changed direct rim row"):
                            module.sweep(files[0], path, engine, 1000000, Path(os.environ[code]), **kwargs)
                        partial["rows"][0]["upper_num"] -= 1
                        path.write_text(json.dumps(run))
            # Reuse the exact coefficient comparison above for the archive checks.
            with patch("site_rim_direct.reconstruct", return_value=jobs):
                result = direct.combine(groups)
                self.assertEqual(result["upper_exact"], "1/log(101/100)")
                self.assertEqual(result["pairs"]["T"]["exp_rate"], str(Q(101, 100)**3))
                self.assertEqual(transfer.verify_upper(result), groups)
                # Lift H while keeping the original T tilt.
                tilt = Q(10101, 10000)
                offer = d/"height.json"
                old.save(offer, transfer.offer_for(groups[0][0], groups[0][2], [tilt], height=True))
                lifted = transfer.certify([[*groups[0], offer], [*groups[1], groups[1][0]]])
                self.assertEqual(lifted["upper_exact"], f"1/log({tilt})")
                for item in lifted["pairs"]["H"]["rows"]:
                    self.assertEqual(Q(item["factor"]), (tilt/Q(plan["tilt"]))**13)
                with self.assertRaisesRegex(ValueError, "two verified contractions"):
                    direct.combine([[groups[0][0], *groups[0][1:][::-1]], groups[1]])
                with self.assertRaisesRegex(ValueError, "different priced upper"):
                    transfer.verify_upper(dict(result, upper="1"))
                groups[0][0].write_bytes(groups[0][0].read_bytes()+b"\n")
                with self.assertRaisesRegex(ValueError, "different pricing source"):
                    transfer.verify_upper(result)


if __name__ == "__main__":
    unittest.main()
