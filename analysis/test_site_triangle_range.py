"""Controls for the global limitation on the specified v4 comparison."""
import unittest
from fractions import Fraction as F

from site_triangle_obstruction import expand
from site_triangle_obstruction_check import endpoint_factor
from site_triangle_range import (
    HIGH,
    LOW,
    Q,
    exp_lower,
    limits,
    piecewise_limits,
    secant,
)


class RangeTests(unittest.TestCase):
    def test_caps_include_the_high_occupation_secant(self):
        args = (F(3555017575185541, 4503599627370496), F(3565711100864563, 4503599627370496),
                F(71337348652926393313072048839674245215320266375,
                  91343852333181432387730302044767688728495783936), F(8285271010901617, 9007199254740992))
        cells = [{"lo": "201/500", "hi": "101/250", "q": "543/500"},
                 {"lo": "101/250", "hi": "103/250", "q": "271/250"},
                 {"lo": "103/250", "hi": "21/50", "q": "10821/10000", "endpoint_gain": "103/101"}]
        rec = piecewise_limits(*args, cells)
        self.assertEqual(rec["power_endpoint_gt"], "4")
        self.assertEqual(rec["direct_endpoint_gt"], "4.02")
        self.assertEqual(endpoint_factor(cells[-1]), F(103, 101))
        for change in ({"lo": "101/250"}, {"hi": "51/100"}, {"endpoint_gain": "104/101"}):
            with self.assertRaises(AssertionError):
                endpoint_factor(cells[-1] | change)
        for change in ({"lo": "41/100"}, {"hi": "421/1000"}, {"q": "1083/1000"}):
            with self.assertRaises(AssertionError):
                piecewise_limits(*args, [*cells[:2], cells[-1] | change])
        with self.assertRaises(AssertionError):
            piecewise_limits(*args[:-1], args[-1]+F(1, 1000), cells)

    def test_secant_in_macro_units(self):
        p, r, u = F(2, 5), F(1, 3), F(21, 50)
        # For the all-open event on a single site the open likelihood
        # is the smaller one and the secant is sharp.
        self.assertEqual(secant(p, r, p, r, u, 1, F(1, 2)), u*u)
        self.assertEqual(secant(p**3, r**3, p, r, u, 3, F(1, 2)), u**6)

    def test_scalar_endpoints_and_directions(self):
        a = F(3555017575185541, 4503599627370496)
        b = F(3565711100864563, 4503599627370496)
        t = F(71337348652926393313072048839674245215320266375,
              91343852333181432387730302044767688728495783936)
        record = limits(a, b, t)
        self.assertEqual(record["direct_endpoint_gt"], "3.93")
        self.assertEqual(record["power_endpoint_gt"], "3.8849")
        self.assertGreater(F(record["H_survival_at_299_500"]), 1/exp_lower(1/F("3.93")))
        # Both endpoint factors, the secant direction and the T unit matter.
        for args in ((b, a, t), (a, b+F(1, 10000), t), (a, b, t**3), (a, b, Q**-3)):
            with self.assertRaises(AssertionError):
                limits(*args)
        self.assertGreater(HIGH**1039, LOW**1000)
        for e in (F(1039, 1000), F(1041, 1000)):
            with self.assertRaises(AssertionError):
                limits(a, b, t, power=e)

    def test_direction_cap_only_shrinks_the_budget(self):
        data = ([F(1)], [(F(1, 2), F(2))], F(2))
        self.assertEqual(expand(*data, scale_cap=F(6, 5)), ([F(6, 5)], F(6, 5)))
        self.assertEqual(expand(*data, scale_cap=F(2)), expand(*data))
        with self.assertRaises(ValueError):
            expand(*data, scale_cap=F())


if __name__ == "__main__":
    unittest.main()
