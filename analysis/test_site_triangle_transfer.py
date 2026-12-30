"""Tests of repricing after the triangular height surcharge."""
import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
from unittest.mock import patch

import site_price_transfer as transfer
import site_priced_exit as direct
import site_triangle_transfer as late
from site_cover import main as cover_main
from site_cover_bracket import bracket
from site_induced_exit import CLUSTER_RULE, RULE, certify
from site_parent_relations import ParentRow
from site_replay_audit import digest, priced_sources


def example(family):
    return {"method": direct.PLAN, "family": family, "tilt": "101/100", "weights": ["1"]*4,
            "mask": [5, -4, 8] if family == "T" else [6, -4, 8],
            "p": "2/5" if family == "T" else "3/5", "multiplier": [100]*4,
            "parent_dual": [[] for _ in range(4)]}


def small_parent(directory):
    """Build the parent from scratch, with a weak two-step T tilt to improve."""
    covers, exits = [], []
    for family, a, b in (("H", "2/3", "3/5"), ("T", "1/2", "2/5")):
        args = ["cover", family, "4", a, b, "--graph", "--max-states", "10000",
                "--backend", os.environ["SITE_GRAPH_EXE"], "--out", str(directory/f"{family}.json")]
        with patch.object(sys, "argv", args):
            cover_main()
        covers.extend(directory.glob(f"{family}_*.json"))
    for family, p, q, mask in (("H", "1/2", "3/2", (5, -4, 8)),
                               ("T", "1/3", "23/20", (5, -4, 8)),
                               ("H", "121/200", "1001/1000", (8, -10, 10)),
                               ("T", "79/200", "1001/1000", (5, -6, 8))):
        path = directory/f"exit{len(exits)}.json"
        certify(family, mask, Q(p), Q(q), [1]*4, 250000, backend=Path(os.environ["SITE_CLIQUE_EXE"]),
                out=path, rule=RULE if family == "H" else CLUSTER_RULE, pair_masses=True, cliques=True)
        exits.append(path)
    parent = directory/"parent.json"
    direct.save(parent, bracket(covers, exits[:3], two_step=exits[3:]))
    return parent


class LateTests(unittest.TestCase):
    def test_redistribution_covers_a_zero_price(self):
        law = ParentRow((Q(1), Q(1)), {}, (("reach", 0, 1, 1),))
        s = Q(2, 5)
        initial = [Q(3, 10), Q(2)]
        shift = ["reach", 0, 1, 1, 1]
        corrected = late.late_prices(initial, law, s, [shift])
        self.assertEqual(corrected, [0, 3])
        self.assertEqual(initial[0], Q(3, 10))
        for x in range(11):
            for y in range(11):
                if y >= x*s:
                    self.assertGreaterEqual(corrected[0]*x+corrected[1]*y, initial[0]*x+initial[1]*y)
        for invalid in ([shift, shift], [["fan", 0, 1, 1, 1]], [["reach", 0, 1, 1, -1]],
                        [["reach", 0, 1, 0, 1]], [["reach", 0, 1, 1, True]]):
            with self.assertRaisesRegex(ValueError, "late reach"):
                late.late_prices(initial, law, s, invalid)

    def test_two_independent_coefficient_calculations(self):
        spec = example("T")
        rows = direct.reconstruct(spec)
        data = late.geometry(spec, rows)
        trial = late.propose(spec, rows, [Q(9, 10)]*4, Q(10101, 10000), data)
        self.assertIsNotNone(trial)
        self.assertTrue(any(trial["late"]))
        with patch("site_rim_bound.solve", side_effect=AssertionError):
            result = late.reconstruct(spec, rows, trial)
        self.assertEqual(len(result), 4)
        self.assertTrue(all(row[2] == new[2] for row, new in zip(rows, result, strict=True)))
        wrong = dict(trial, late=[[["reach", 0, 0, 0, 1]], *trial["late"][1:]])
        with self.assertRaisesRegex(ValueError, "late reach"):
            late.reconstruct(spec, rows, wrong, data=data)
        with self.assertRaises(AssertionError):
            late.replay(data, wrong)
        with self.assertRaisesRegex(ValueError, "invalid T transfer"):
            late.reconstruct(spec, rows, dict(trial, anchor="1"), data=data)
        with self.assertRaisesRegex(ValueError, "selector order"):
            late.geometry(spec, [(*rows[0][:2], rows[0][2][::-1], rows[0][3]), *rows[1:]])
        with patch.object(late, "replay", return_value=[]), self.assertRaisesRegex(ValueError, "independent"):
            late.reconstruct(spec, rows, trial, data=data)

    @unittest.skipUnless(all(os.getenv(name) for name in ("SITE_CLIQUE_EXE", "SITE_EXIT_REPLAY_EXE",
                                                          "SITE_GRAPH_EXE")),
                         "compiled integer, pair and quotient backends")
    def test_paired_comparison_and_audit(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            parent = small_parent(Path(tmp))
            groups, evidence = [], {}
            tilt = Q(10101, 10000)
            for fam in ("H", "T"):
                src, primary, exact, offer = [Path(tmp)/(fam+x) for x in ("", "pair", "integer", "offer")]
                direct.save(src, example(fam))
                for path, engine, name in ((primary, "pair", "SITE_CLIQUE_EXE"),
                                           (exact, "integer", "SITE_EXIT_REPLAY_EXE")):
                    record = direct.sweep(src, path, engine, 100000, Path(os.environ[name]))
                    self.assertTrue(record["verified"])
                    evidence[path] = (digest(path), len(evidence)+1,
                                      {"plan": src.as_posix(), "plan_sha256": digest(src),
                                       "engine": engine, "family": fam, "contraction": True})
                proposal = transfer.offer_for(src, exact, [tilt], late=fam == "T", height=fam == "H")
                direct.save(offer, proposal)
                groups.append([src, primary, exact, offer])
            with (patch("site_rim_bound.solve", side_effect=AssertionError),
                  patch("site_triangle_transfer.propose", side_effect=AssertionError),
                  patch("site_price_transfer.propose", side_effect=AssertionError)):
                result = transfer.certify(groups)
                self.assertEqual(result["upper_exact"], f"1/log({tilt})")
                self.assertEqual(result["pairs"]["T"]["exp_rate"], str(tilt**3))
                self.assertEqual(priced_sources(result, lambda path, _: evidence[path]), 4)
                self.assertEqual(transfer.verify(result), groups)
                joined, checked = transfer.join(parent, result)
                self.assertEqual(checked, groups)
                self.assertEqual(joined["p_star"], {"lower": "1/2", "upper": "2/3"})
                self.assertEqual(joined["a_star"]["lower"], json.loads(parent.read_bytes())["a_star"]["lower"])
                self.assertEqual(joined["a_star"]["upper"], result["upper"])
                saved = Path(tmp)/"joined.json"
                direct.save(saved, joined)
                with patch.object(sys, "argv", ["transfer", "check", str(saved)]):
                    transfer.main()
                bad = dict(joined, p_star={"lower": "3/5", "upper": "2/3"})
                with self.assertRaisesRegex(ValueError, "different priced bracket"):
                    transfer.join(parent, result, saved=bad)
                h = groups[0][-1]
                original = h.read_bytes()
                h.write_text(json.dumps(dict(json.loads(original), height=1)))
                with self.assertRaisesRegex(ValueError, "height lift"):
                    transfer.certify(groups)
                h.write_bytes(original)
                groups[1][2].write_bytes(groups[1][1].read_bytes())
                with self.assertRaisesRegex(ValueError, "missing independent"):
                    transfer.certify(groups)


if __name__ == "__main__":
    unittest.main()
