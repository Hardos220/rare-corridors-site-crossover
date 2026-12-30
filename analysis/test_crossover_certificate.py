import unittest
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

from plane_rate_summary import (SCALE, validate_exit_record, exit_key_parameters,
                                lifted_tilt, checked_two_step, checked_exit)
from site_crossover_certificate import coefficient_bounds, read_interval, reciprocal_log_bound
from site_induced_exit import CLUSTER_RULE, certify
from site_strip_certify import METHOD, exit_test, honeycomb, triangular_primitive
import plane_rate_summary


class CrossoverCertificateTests(unittest.TestCase):
    def sample(self, family="T"):
        cell = honeycomb() if family == "H" else triangular_primitive()
        p, q = Fraction(1, 10), Fraction(6, 5)
        record = exit_test(cell, 1, -1, 1, p, q, 1000, aligned=True)
        record["rate_scale"] = 1 if family == "H" else 3
        self.assertTrue(record["verified"])
        return dict(method=METHOD, family=family,
                    results={f"{p} exit 1 -1 1 {q} aligned": record})

    def verify(self, data):
        p, q, record = exit_key_parameters(data)
        validate_exit_record(data, Path("test.json"), data["family"], p, q, record)

    def test_honeycomb_exit_requires_both_orbits(self):
        data = self.sample("H")
        self.verify(data)
        rec = next(iter(data["results"].values()))
        rec["orbits"][1]["root_vertex"] = [0, 0, 0]
        with self.assertRaises(ValueError):
            self.verify(data)
        rec["orbits"].pop()
        with self.assertRaises(ValueError):
            self.verify(data)

    def test_triangular_exit_accepts_complete_no_pruning_record(self):
        self.verify(self.sample())
        for key, value in [("checkpoint_version", 1), ("complete", False),
                           ("frontier_pruning", "noncrossing"), ("backend_protocol", 1),
                           ("rate_scale", 1), ("p", "9/10"), ("q", "7/5"),
                           ("exit_rule", "unspecified")]:
            data = self.sample()
            next(iter(data["results"].values()))[key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.verify(data)
        for value in (-1, 0, SCALE, SCALE + 1, 0.5):
            data = self.sample()
            rec = next(iter(data["results"].values()))
            rec["orbits"][0]["weight_upper_num"] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.verify(data)

    def test_legacy_exit_and_stale_rate_summary_rejected(self):
        data = self.sample()
        data["method"] = "site-finite-box-v1"
        with self.assertRaisesRegex(ValueError, "v2"):
            self.verify(data)
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "old.json"
            path.write_text(json.dumps({"method": "site-plane-rate-interval-v1",
                                        "tau_lower": 0.1, "tau_upper": 0.9}))
            with self.assertRaisesRegex(ValueError, "v2"):
                read_interval(path)

    def test_summary_rechecks_sources_and_direction_of_transfer(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            source, strip, out = (directory / name for name in ("exit.json", "strip.json", "rate.json"))
            data = self.sample()
            source.write_text(json.dumps(data))
            # Synthetic binary interval for testing file handling only.
            d = dict(mode="site", family="T", width=2, p="1/12",
                     topology="open-planar-strip", frontier_pruning="none",
                     longitudinal_coordinate="macroscopic-B", states=1,
                     vector_min=1, vector_max=1, vector_hex=[1.0.hex()],
                     rho_lower=0.125, rho_upper=0.25, rho_lower_hex=0.125.hex(),
                     rho_upper_hex=0.25.hex(), tau_lower=1.3862943611198906,
                     tau_upper=2.0794415416798357)
            strip.write_text(json.dumps(d))
            args = ["plane_rate_summary.py", str(source), str(strip),
                    "--out", str(out), "--target-occupation"]
            with patch("sys.argv", args + ["9/100"]), redirect_stdout(io.StringIO()):
                plane_rate_summary.main()
            self.assertEqual(read_interval(out)["rate_scale"], 3)
            for p in ("1/9", "1/13"):
                altered = json.loads(out.read_bytes())
                altered["occupation"] = p
                invalid = directory / "altered.json"
                invalid.write_text(json.dumps(altered))
                with self.assertRaises(ValueError):
                    read_interval(invalid)
            strip.write_text(json.dumps(dict(d, frontier_pruning="noncrossing-planar")))
            with self.assertRaises(ValueError):
                read_interval(out)
            strip.write_text(json.dumps(d))
            next(iter(data["results"].values()))["complete"] = False
            source.write_text(json.dumps(data))
            with self.assertRaises(ValueError):
                read_interval(out)

    def test_all_induced_rows_required_and_reusable(self):
        for family, count in (("H", 4), ("T", 3)):
            args = (family, (1, -1, 1), Fraction(1, 10), Fraction(6, 5),
                    [Fraction(1)]*count, 1000)
            with tempfile.TemporaryDirectory() as temp:
                out = Path(temp) / "rows.json"
                data = certify(*args, out=out)
                self.verify(data)
                with patch("site_induced_exit.row_sum", side_effect=AssertionError):
                    self.assertEqual(certify(*args, out=out), data)
            for field in ("missing", "forbidden", "sum", "factors", "peak", "layout"):
                bad = deepcopy(data)
                rec = next(iter(bad["results"].values()))
                if field == "missing":
                    rec["rows"].pop()
                elif field == "forbidden":
                    rec["rows"][0]["forbidden"].clear()
                elif field == "sum":
                    rec["rows"][0]["weight_upper_num"] = SCALE
                elif field == "peak":
                    rec["rows"][0]["peak"] = rec["max_states"]+1
                elif field == "layout":
                    rec["layout"] = "pair-masses-v1"
                else:
                    rec["factors"][0] = "2"
                with self.subTest(field=field), self.assertRaises(ValueError):
                    self.verify(bad)

    def test_probe_coverage_and_rate_units(self):
        h, t = Path("H"), Path("T")
        def strip(path):
            return (("H", Fraction(3, 5), Fraction(3, 4)) if path == h else
                    ("T", Fraction(2, 5), Fraction(4, 5)))

        def lower(path, *, lift=False):
            return (("H", Fraction(3, 5), Fraction(6, 5), 1) if path == h else
                    ("T", Fraction(2, 5), Fraction(21, 20), 3))

        with patch("site_crossover_certificate.checked_strip", side_effect=strip), \
                patch("site_crossover_certificate.checked_exit", side_effect=lower):
            bounds = coefficient_bounds([h, t], [h, t])
        self.assertEqual(bounds["lower_exact"], "1/log(4/3)")
        self.assertEqual(bounds["upper_exact"], "1/log(9261/8000)")
        with patch("site_crossover_certificate.checked_strip",
                   side_effect=[("H", Fraction(7, 10), Fraction(3, 4)), strip(t)]), \
                patch("site_crossover_certificate.checked_exit",
                      side_effect=[("H", Fraction(1, 2), Fraction(6, 5), 1), lower(t)]):
            self.assertEqual(coefficient_bounds([h, t], [h, t]),
                             {"lower": None, "upper": None})

    def test_last_contact_cannot_reuse_grouped_entrances(self):
        args = ("T", (2, -1, 2), Fraction(1, 10), Fraction(6, 5))
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "test.json"
            with redirect_stdout(io.StringIO()):
                data = certify(*args, [12, 11, 9, 8], 10000, out=out, rule=CLUSTER_RULE)
            self.verify(data)
            with self.assertRaisesRegex(ValueError, "different calculation"):
                certify(*args, [12, 10, 8], 10000, out=out)
            rec = next(iter(data["results"].values()))
            rec["rows"][0]["paired_exits"] += 1
            with self.assertRaises(ValueError):
                self.verify(data)

    def test_two_step_check_preserves_one_step_rejection(self):
        args = ("T", (2, -1, 2), Fraction(1, 5), Fraction(11, 10))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cluster.json"
            data = certify(*args, [1, 10, 10, 10], 10000, rule=CLUSTER_RULE)
            path.write_text(json.dumps(data))
            original = path.read_bytes()
            with self.assertRaises(ValueError):
                checked_exit(path, lift=True)
            f, p, q, scale, proof = checked_two_step(path)
            self.assertEqual((f, p, q, scale), ("T", args[2], args[3], 3))
            self.assertFalse(proof["one_step_verified"])
            self.assertTrue(proof["two_step_verified"])
            self.assertLess(max(map(Fraction, proof["two_step_upper"])), 1)
            self.assertEqual(path.read_bytes(), original)
            for key, value in [("verified", True), ("complete", False), ("rate_scale", 1),
                               ("frontier_pruning", "nc"), ("backend_protocol", 3)]:
                altered = deepcopy(data)
                next(iter(altered["results"].values()))[key] = value
                path.write_text(json.dumps(altered))
                with self.subTest(key=key), self.assertRaises(ValueError):
                    checked_two_step(path)
            failing = certify(*args, [1, 30, 30, 30], 10000, rule=CLUSTER_RULE)
            path.write_text(json.dumps(failing))
            with self.assertRaisesRegex(ValueError, "inconclusive"):
                checked_two_step(path)

    def test_decimal_endpoints_are_strictly_outward(self):
        with localcontext() as ctx:
            ctx.prec = 55
            for x in [Fraction(51, 50)**3, Fraction(10, 7), Fraction(7, 3)]:
                target = 1/(Decimal(x.numerator)/x.denominator).ln()
                self.assertLess(Decimal(reciprocal_log_bound(x, lower=True)), target)
                self.assertGreater(Decimal(reciprocal_log_bound(x, lower=False)), target)

    def test_height_bound_uses_strict_integer_threshold(self):
        q = Fraction(11, 10)
        worst = SCALE * 15 // 16
        improved = lifted_tilt(q, worst, 24)
        self.assertGreater(improved, q)
        self.assertLess(worst * (improved/q)**24, SCALE)
        self.assertGreaterEqual(worst * (improved/q + Fraction(1, 10**6))**24, SCALE)
        self.assertEqual(lifted_tilt(q, SCALE-1, 3), q)
        with self.assertRaises(ValueError):
            lifted_tilt(q, SCALE, 3)


if __name__ == "__main__":
    unittest.main()
