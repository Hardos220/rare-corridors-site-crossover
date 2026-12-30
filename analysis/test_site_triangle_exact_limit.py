"""Controls for the exact-selector obstruction, certificate report Section 6.39."""
import unittest
from fractions import Fraction as Q
from itertools import product

import site_triangle_exact_check as independent
from site_triangle_exact_limit import (
    LAST,
    ROUNDING,
    R,
    charge_floor,
    growth,
    lower_total,
)


class ExactSelectorTests(unittest.TestCase):
    def test_fan_credits_against_conditional_enumeration(self):
        # Four neighbours of the middle vertex; allow all three extra chords.
        edges = ((0, 1), (1, 2), (2, 3), (0, 4), (1, 4), (2, 4), (3, 4))
        for s in (R, LAST):
            p, d = s.numerator, s.denominator
            weight = [p**j*(d-p)**(5-j) for j in range(6)]
            for bits in product((0, 1), repeat=3):
                arcs = list(edges)+[a for a, b in zip(((0, 2), (1, 3), (0, 3)), bits, strict=True) if b]
                for source in range(16):
                    pair = either = one = middle = opened = 0
                    for live in range(32):
                        reached = source & live
                        while True:
                            old = reached
                            for a, b in arcs:
                                edge = 2**a+2**b
                                if reached & edge:
                                    reached |= live & edge
                            if old == reached:
                                break
                        w = weight[live.bit_count()]
                        ends = (reached & 9).bit_count()
                        middle += w*bool(reached & 16)
                        opened += w*ends
                        if not live & 16:
                            either += w*ends
                            one += w*(reached & 1)
                            pair += w*(ends == 2)
                    fan = either-(1-s)*(opened-s*middle)
                    for credit in (fan, s**3*one, s**3*either/(1+s*s)):
                        self.assertLessEqual(credit, pair)
                        self.assertLessEqual(credit, s*either/2)

    def test_power_gain_and_closure(self):
        # A length-two forced prefix followed by at least one success.
        for n in (1, 3, 6, 10):
            initial = R**2*(1-(1-R)**n)
            for a in (R**3, initial, initial/7):
                for lo in (R, Q("0.4053"), LAST):
                    for closed in (0, 1):
                        actual = lo**2*(1-(1-lo)**n)*(1-lo)**closed
                        self.assertLessEqual((growth(a, lo)+initial-a)*(1-lo)**closed, actual)
        self.assertEqual(growth(R**7, LAST), LAST**7)
        with self.assertRaises(AssertionError):
            growth(R, LAST)

    def test_rounding_guard(self):
        sample = dict.fromkeys(range(142), Q(31))
        check = {"peak": 26_000_000, "upper": True, "num": 2**96}
        self.assertEqual(lower_total(check, sample, sample, 400), 1-ROUNDING)
        for bad in ({"peak": 26_000_001}, {"upper": False}):
            with self.assertRaises(AssertionError):
                lower_total(check | bad, sample, sample, 400)
        with self.assertRaises(AssertionError):
            lower_total(check, sample, sample | {0: 32}, 400)

    def test_dual_floor_and_tampering(self):
        a, b = ((0, 0, 1), 0), ((0, 1, 0), 1)
        lower = {a: R**3, b: R**4}
        weights = {a: Q(11), b: Q(13)}
        c = {a: Q(14), b: Q(17)}
        # The separate replay rejects truncated rows, including synthetic ones.
        for j in range(140):
            key = (0, j+2, 1), 0
            lower[key], weights[key], c[key] = R**10, Q(1), Q(2)
        record = charge_floor(c, lower, weights, Q(6, 5), LAST)

        def replay(item):
            independent.test_row(c, (None, None, None, lower, weights), LAST, Q(6, 5)+ROUNDING, item)

        replay(record)
        for bad in ({"excess_multiplier": "2"}, {"floor_1e12": record["floor_1e12"]+1},
                    {"tube_floor_1e12": 0}, {"coefficients_sha256": "0"*64}):
            with self.assertRaises(AssertionError):
                replay(record | bad)
        with self.assertRaises(AssertionError):
            charge_floor(c | {a: -1}, lower, weights, Q(6, 5), LAST)

    def test_positive_height_tangent(self):
        # (1+x)^d >= 1+d*x for integer d, x >= 0, including negative d.
        for slope in range(-26, 29):
            far = 1+Q(slope, 26) if slope > 0 else 0
            for x in (Q(), Q(1, 52), Q(1, 26), Q(1, 10), Q(1)):
                t = min(1, 26*x)
                self.assertGreaterEqual((1+x)**slope, 1-t+t*far)


if __name__ == "__main__":
    unittest.main()
