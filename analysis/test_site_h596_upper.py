"""Small tests for a comparison independent of cylinder vector decoding."""
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO

import site_h596_upper as upper


class UpperTests(unittest.TestCase):
    def setUp(self):
        self.doc = {"H": {"exit_occupation": "11919/20000"}, "T": {"exit_occupation": "8081/20000"},
                    "a_star": {"upper": "4.324393232623", "upper_exact": "1/log(393803/312500)"}}
        self.h, self.t = F(393803, 312500), F(27003269, 25000000)

    def test_inputs_are_limited_to_exits_and_inherited_results(self):
        self.assertEqual(len(upper.INPUTS), len(set(upper.INPUTS)))
        self.assertTrue(set(upper.cert.PROBES).isdisjoint(upper.INPUTS))
        self.assertEqual({int(p.parents[1].name) for p in upper.GPUQ},
                         {8281, 8343, 8345, 8380, 8381, 8403, 8408, 8447})
        self.assertTrue({upper.cert.PRIMARY, upper.cert.LIFT, upper.cert.ROWS, upper.cert.LOWER,
                         upper.PREVIOUS, *upper.cert.PRICES} <= set(upper.INPUTS))

    def test_complementary_rates_and_scale(self):
        with redirect_stdout(StringIO()):
            upper.check_rate(self.doc, self.h, self.t)
        with self.assertRaisesRegex(ValueError, "rate units"):
            upper.check_rate(self.doc, self.h, self.t-F(1, 10**8))
        self.doc["T"]["exit_occupation"] = "101/250"
        with self.assertRaisesRegex(ValueError, "complementary"):
            upper.check_rate(self.doc, self.h, self.t)

    def test_outward_decimal(self):
        for bad in ("4.324393232622", "4.324393232624"):
            self.doc["a_star"]["upper"] = bad
            with self.assertRaisesRegex(ValueError, "rounding"):
                upper.check_rate(self.doc, self.h, self.t)


if __name__ == "__main__":
    unittest.main()
