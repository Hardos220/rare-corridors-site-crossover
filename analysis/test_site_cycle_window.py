"""Exact controls for both implementations of the finite cycle-window correction."""
import unittest
from fractions import Fraction as Q
from itertools import product

from site_cycle_window import ceiling, errors, h_chord
from site_cycle_window_check import check_chord, check_rates, tails


class CycleWindowTests(unittest.TestCase):
    def test_direct_series_and_boundary(self):
        w, b, z = 3, Q(7, 10), Q(9, 8)
        for q, s, j in product((1, 2), (Q(1, 3), Q(3, 5)), (0, 1, 10)):
            limit = j+3
            c = w*(1+(q-1)/s)
            full = c*(1/(1-b*z)+1/(1-b/z)-1)
            far = full-c*sum(z**u*b**abs(u) for u in range(-j, j+1))
            edge = w*q*sum(z**u for u in range(-j, j+1))*2*s*c*b**(limit+1)/(1-b)
            args = w, q, s, b, z, j, limit
            exact, rounded = (far, edge), tails(*args)
            for x, y in zip(exact, rounded, strict=True):
                self.assertLessEqual(x, y)
                self.assertLess(y-x, Q(1, 10**28))
            outer, boundary = errors(*args)
            self.assertEqual(outer, ceiling(far))
            self.assertEqual(boundary, ceiling(edge/(1-z**(-2*j-1))))

    def test_chord_pass_and_fail(self):
        first, last = Q(76, 100), Q(79, 100)
        p = Q(5923, 10000)
        self.assertEqual(h_chord(p, first, last, Q(77, 100)), Q(8, 115))
        check_chord(Q(77, 100), first, last)
        with self.assertRaises(ValueError):
            h_chord(p, first, last, first)
        with self.assertRaises(AssertionError):
            check_chord(first, first, last)

    def test_triangular_primitive_rate(self):
        row = {"z": "13657/12500", "b": "913/1000", "rate_floor": "26556/100000"}
        lower = Q("3.665644514600")
        self.assertEqual(check_rates(row, 3, lower), (Q(row["b"]), Q(row["z"])))
        with self.assertRaises(AssertionError):
            check_rates(row, 1, lower)
        with self.assertRaises(AssertionError):
            check_rates(row | {"rate_floor": "1/4"}, 3, lower)

    def test_invalid_windows_and_critical_products(self):
        for b, j, limit in ((Q(4, 5), 0, 5), (Q(3, 5), 2, 2), (Q(1, 2), -1, 5)):
            args = 3, 1, Q(2, 5), b, Q(5, 4), j, limit
            with self.assertRaises(ValueError):
                errors(*args)
            with self.assertRaises(AssertionError):
                tails(*args)
