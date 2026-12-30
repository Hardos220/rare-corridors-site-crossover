"""Exact controls for the two H price comparisons and for intermediate T bounds."""
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import site_outer_remainder as remainder
import site_outer_transfer as exterior
import site_price_transfer as transfer
import site_priced_exit as direct
import site_triangle_check as independent
import site_triangle_ring as ring
import site_triangle_transfer as triangle
from site_exit_tubes import calculate
from site_induced_exit import entrance_types, row_graph
from test_site_triangle_transfer import example


class TransferTests(unittest.TestCase):
    def test_zero_and_tiny_prices_in_either_sum(self):
        tiny = Q(1, 10**16)
        old = [(None, None, [0, 1, 2], [Q(), tiny, Q(1)])]*4
        first = [[Q(), 2*tiny, Q(1, 3)]]*4
        second = [[Q(), tiny, Q(3, 2)]]*4
        factors = exterior.factors(old, (first, second))
        self.assertEqual(factors, [(2, Q(3, 2))]*4)
        for i in (0, 1):
            wrong = [first, second]
            wrong[i] = [[tiny, Q(), Q(1)]]*4
            with self.assertRaisesRegex(ValueError, "uncovered H selector"):
                exterior.factors(old, wrong)
        with self.assertRaisesRegex(ValueError, "missing H price row"):
            exterior.factors(old, (first[:-1], second))
        with self.assertRaisesRegex(ValueError, "invalid H price row"):
            exterior.factors([(None, None, [0]*3, [Q()]*3)]*4, (first, second))

    def test_residual_is_paid_once_for_each_sum(self):
        old = [(None, None, [0, 1, 2], [Q(1), Q(2), Q()])]*4
        first = [[Q(2), Q(1), Q()]]*4
        second = [[Q(1), Q(3), Q()]]*4
        lower = [[Q(1, 10), Q(1, 4), Q(1, 3)]]*4
        factors = exterior.factors(old, (first, second))

        def price(limit, ratios=factors):
            return remainder.compare(old, (first, second), lower, [limit]*4, ratios)

        for row in price(Q(4, 5)):
            self.assertEqual(Q(row["remainder"]), Q(1, 5))
            self.assertEqual(Q(row["strong_upper"]), Q(17, 20))
            self.assertEqual(Q(row["anchor_upper"]), Q(23, 20))
            self.assertEqual(row["upper"], row["anchor_upper"])
        with self.assertRaisesRegex(ValueError, "negative H remainder"):
            price(Q(1, 2))
        with self.assertRaisesRegex(ValueError, "no initial H contraction"):
            price(Q(1))
        with self.assertRaisesRegex(ValueError, "invalid H residual domination"):
            price(Q(4, 5), [(Q(2), Q(1))]*4)

    def test_tubes_in_a_shorter_mask_and_thinning(self):
        from site_exit_tubes import selectors
        cell, keys = entrance_types("H")
        spec = dict(example("H"), mask=[2, -2, 3], p="1/2")
        rows = []
        for key in keys:
            start, _, graph = row_graph(cell, keys, key, *spec["mask"])
            rows.append((start, graph, list(selectors("H", graph)), []))
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            src = Path(tmp)/"short.json"
            data = calculate("H", (2, -2, 2), Q(5, 8), 9, 5000, None, src)
            full = calculate("H", spec["mask"], Q(1, 2), 12, 5000, None, Path(tmp)/"full.json")
            ref = remainder.reference(src)
            result = remainder.lower_masses(spec, rows, ref)
            values = [v for row in result for v in row]
            self.assertTrue(any(values) and 0 in values)
            for m, item in zip(values, full["selectors"], strict=True):
                self.assertLessEqual(m, Q(item["num"], full["scale"]))
            for bad in (dict(spec, p="2/3"), dict(spec, mask=[2, -2, 1]), dict(spec, family="T")):
                with self.assertRaisesRegex(ValueError, "incompatible H remainder"):
                    remainder.lower_masses(bad, rows, ref)
            data["selectors"].reverse()
            src.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "wrong H remainder source"):
                remainder.lower_masses(spec, rows, ref)
            with self.assertRaisesRegex(ValueError, "invalid selector"):
                remainder.lower_masses(spec, rows, remainder.reference(src))

    def test_exterior_coefficients_without_solving(self):
        plan = dict(example("H"), mask=[14, -11, 24], weights=["12", "10", "11", "9"])
        old = direct.reconstruct(plan)
        data = exterior.geometry(plan, old)
        tilt = Q(51, 50)
        rates, groups = exterior.model(data, tilt)
        x = [7, 11, 13, 17]
        grid = exterior.rim.GRID
        # An intentionally loose feasible majorant: buy the entire central
        # resource twice. No optimization or external data are necessary.
        tables = {key: [[2*grid]+[0]*8]*len(exterior.rim.interior(int(key[0]), Q(plan["p"])))
                  for key in rates}
        envelopes = {f"{key}:{i}:{k}": [0, 0, 2*x[int(key.split(':')[1])], 0, 0]
                     for i, group in enumerate(groups) for k, (key, _, _) in group.items()}
        offer = {"method": exterior.METHOD, "family": "H", "mask": plan["mask"], "p": plan["p"],
                 "anchor": plan["tilt"], "tilt": str(tilt), "tables": tables, "multiplier": x,
                 "parent_dual": [[], [], [], []], "envelope": envelopes}
        with patch("site_rim_bound.solve", side_effect=AssertionError):
            rows = transfer.compare(plan, offer, [Q(1, 100)]*4, original=old)
        self.assertEqual(len(rows), 4)
        self.assertTrue(any(row["factor"] != row["anchor_factor"] for row in rows))
        for row in rows:
            self.assertEqual(Q(row["upper"])*100, max(Q(row["factor"]), Q(row["anchor_factor"])))
        for wrong in (dict(offer, anchor="1"), dict(offer, tilt="1"), dict(offer, verified=True),
                      dict(offer, family="T"), dict(offer, p="1/2")):
            with self.assertRaisesRegex(ValueError, "invalid H exterior transfer"):
                exterior.reconstruct(plan, old, wrong, data=data)
        with self.assertRaisesRegex(ValueError, "different H selector"):
            exterior.geometry(plan, [(*old[0][:2], old[0][2][::-1], old[0][3]), *old[1:]])

    def test_intermediate_triangular_tilts(self):
        plan = example("T")
        rec, tube, kernel, parents, bridges, sets, jumps = triangle.geometry(plan, direct.reconstruct(plan))
        p, start = Q(plan["p"]), Q(plan["tilt"])
        fixed = []
        for row, law in zip(kernel, parents, strict=True):
            for key, base in zip(row, law.base, strict=True):
                row[key] = key[3]*base/10**6
            fixed.append((Q(), [(Q(1, 10**6), Q(1))]*len(row)))
        args = (start, kernel, [Q()]*4, p, parents, start, jumps)
        end, stages = ring.strengthen(*args, targets=[Q(26, 25), Q(21, 20)])
        self.assertEqual(len(stages), 2)
        types = [r["entrance"] for r in rec["rows"]]
        inputs = rec, tube, {"bridges": bridges}, p, types, sets, fixed
        with patch.object(ring, "search", side_effect=AssertionError):
            self.assertEqual(ring.strengthen(*args, saved=stages), (end, stages))
            bound = start
            for step in stages:
                bound = independent.check_step(*inputs, bound, step)
            self.assertEqual(bound, end)
            with self.assertRaises(AssertionError):
                independent.check_step(*inputs, start, stages[1])
            for change in ({"row_upper": ["0"]*4}, {"anchor": str(end)}, {"tilt": str(end)}):
                wrong = {**stages[0], **change}
                with self.assertRaises(ValueError):
                    ring.strengthen(*args, saved=[wrong, stages[1]])
                with self.assertRaises(AssertionError):
                    independent.check_step(*inputs, start, wrong)
            with self.assertRaises(ValueError):
                ring.strengthen(*args, saved=[])
            with self.assertRaises(ValueError):
                ring.strengthen(*args, saved=stages[::-1])


if __name__ == "__main__":
    unittest.main()
