"""Small rejection tests for the H595/T405 plane comparison, without the large probes."""
import unittest
from fractions import Fraction as Q
from unittest.mock import patch

import site_h595_certificate as cert


class PlaneComparison(unittest.TestCase):
    def setUp(self):
        self.parent = {
            "verified": True, "method": "site-plane-crossover-cover-v1",
            "p_star": {"lower": "585053/1000000", "upper": "601971/1000000"},
            "a_star": {"lower": "3.665627303583", "upper": "4.463811292507"},
            "g_minus": {"sign": "positive", "extension": {
                "exit_occupation": "585053/1000000", "exact_product": "1001/1000"}},
            "g_plus": {"sign": "negative", "extension": {
                "exit_occupation": "398029/1000000", "exact_product": "10000001/10000000"}},
        }
        self.lower = {"verified": True, "method": "site-quotient-window-v1",
                      "plane_upper_bound": False, "plane_a_star_gt": "3.665644514600"}
        self.price = {
            "verified": True, "method": cert.transfer.METHOD, "upper": "4.220116245781",
            "upper_exact": f"1/log({Q(108219, 100000)**3})", "pairs": {},
            "original": {"verified": True, "method": "site-direct-rim-upper-v1",
                         "upper": "4.244452754536", "upper_exact": f"1/log({Q(10817, 10000)**3})",
                         "pairs": {}},
        }
        self.rows = {
            "H": [{"raw_upper": "1/2", "strong_upper": "3/4", "anchor_upper": "2/3",
                   "remainder": "1/8", "upper": "3/4"} for _ in range(4)],
            "T": [{"raw_upper": "1/2", "factor": "3/2", "upper": "3/4"} for _ in range(4)],
        }
        self.data, self.hashes = {}, {}
        for f, (group, p, mask, initial, tilt, units, count) in cert.SPECS.items():
            plan, pair, integer, offer = group
            common = {"family": f, "p": p, "mask": mask}
            self.data[plan] = dict(common, tilt=initial)
            self.data[offer] = dict(common, tilt=tilt, anchor=initial)
            for path, engine, scale in ((pair, "pair", 2**128), (integer, "integer", 2**96)):
                rows = [{"entrance": i, "selectors": count//4, "prices_sha256": str(i), "upper_num": scale//2}
                        for i in range(4)]
                self.data[path] = dict(common, engine=engine, rows=rows, scale=scale, rate_scale=units,
                                       complete=True, verified=True, tilt=initial, plan_sha256=cert.PINS.get(
                                           plan, cert.honey.PINS.get(plan)))
            paths = [x.as_posix() for x in group]
            self.hashes.update({k: f+str(i) for i, k in enumerate(paths)})
            self.price["pairs"][f] = {"occupation": p, "exp_rate": str(Q(tilt)**units), "paths": paths,
                                      "sha256": [self.hashes[k] for k in paths], "rows": self.rows[f]}
            self.price["original"]["pairs"][f] = {"occupation": p, "exp_rate": str(Q(initial)**units),
                                                  "sources": {k: self.hashes[k] for k in paths[:3]}}

    def prices(self):
        with patch.object(cert, "read", side_effect=self.data.__getitem__):
            cert.check_prices(self.price, self.rows["H"], self.rows["T"], self.hashes)

    def test_intersection_and_both_reciprocal_logs(self):
        self.prices()
        answer = cert.intersection(self.parent, self.lower, self.price)
        self.assertEqual(answer["a_star"]["width"], "0.554471731181")
        self.assertEqual(answer["p_star"], self.parent["p_star"])

    def test_wrong_sign_or_non_strict_extension(self):
        for key in ("g_minus", "g_plus"):
            for change in (patch.dict(self.parent[key], sign="negative" if key == "g_minus" else "positive"),
                           patch.dict(self.parent[key]["extension"], exact_product="1")):
                with change, self.assertRaisesRegex(ValueError, "sign extension"):
                    cert.intersection(self.parent, self.lower, self.price)

    def test_t_sign_needs_complement(self):
        self.parent["g_plus"]["extension"]["exit_occupation"] = self.parent["p_star"]["upper"]
        with self.assertRaisesRegex(ValueError, "sign extension"):
            cert.intersection(self.parent, self.lower, self.price)

    def test_wrong_last_digit_in_either_direction(self):
        for wrong in ("4.220116245780", "4.220116245782"):
            with self.assertRaisesRegex(ValueError, "rounding"):
                cert.check_rounding(Q(108219, 100000)**3, wrong)

    def test_primitive_t_rate_is_insufficient(self):
        self.price["pairs"]["T"]["exp_rate"] = "108219/100000"
        with self.assertRaisesRegex(ValueError, "macroscopic rate"):
            self.prices()

    def test_wrong_limiting_branch(self):
        self.price["upper_exact"] = "1/log(6337/5000)"
        with self.assertRaisesRegex(ValueError, "limiting branch"):
            self.prices()

    def test_permuted_sweeps(self):
        for group in (cert.honey.GROUP, cert.T_GROUP):
            _, pair, integer, _ = group
            swap = {pair: self.data[integer], integer: self.data[pair]}
            with patch.dict(self.data, swap), self.assertRaisesRegex(ValueError, "incomplete"):
                self.prices()

    def test_matching_sweeps_can_both_omit_one_selector(self):
        for p in cert.T_GROUP[1:3]:
            self.data[p]["rows"][0]["selectors"] -= 1
        with self.assertRaisesRegex(ValueError, "geometry or units"):
            self.prices()

    def test_wrong_offer_digest(self):
        self.hashes[cert.collect.OFFER.as_posix()] = "other"
        with self.assertRaisesRegex(ValueError, "different price inputs"):
            self.prices()

    def test_no_equality_at_contraction_boundary(self):
        self.rows["T"][1].update(factor="2", upper="1")
        with self.assertRaisesRegex(ValueError, "T domination"):
            self.prices()

    def test_missing_parent_evidence(self):
        short = {"jobs": cert.JOBS, "selectors": 1951}
        with patch.object(cert, "coverage", return_value=short), self.assertRaisesRegex(ValueError, "incomplete"):
            cert.replays()


if __name__ == "__main__":
    unittest.main()
