"""Controls for interval charges in the finite triangular pricing test."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from site_triangle_obstruction import detour, expand, two_starts
import site_triangle_obstruction_check as checker
from site_triangle_obstruction_check import check_endpoint, direction
from site_triangle_ring import closed_options, discount, pair_options


class TriangleObstructionTests(unittest.TestCase):
    def test_extra_budget_binds_prices_capacity_and_digests(self):
        # Tiny row data isolate the budget check from the geometric checks
        # of the production masks. Include a zero price and a closed parent.
        p, unit = checker.R, 2**96
        z, u, v = (0, 0, 1), (0, 0, 0), (0, -1, 0)
        ends = {z: [u, v]}
        terms = [((z, u, None, (0, -1)), "0"), ((z, v, u, (0, -1)), "2")]
        mass = Q(1, 128)
        known = 2*(1-p)*mass
        row = (None, ends, {(z, j): mass for j in range(2)}, {(z, j): Q(1) for j in range(2)}, Q(1))
        data = [[row]*4]*2
        with tempfile.TemporaryDirectory() as tmp, patch.object(checker, "contacts", return_value=({}, {})):
            def source(name, doc):
                path = Path(tmp)/name
                raw = json.dumps(doc).encode()
                path.write_bytes(raw)
                return dict(path=str(path), sha256=sha256(raw).hexdigest())

            spec = dict(family="T", mask=[9, -10, 15], p=str(p), tilt="4313/4000")
            plan = source("plan", spec)
            prices = sha256(repr(terms).encode("ascii")).hexdigest()
            report = dict(spec, method="site-priced-exit-v1", scale=unit, mode="site", engine="integer",
                          rate_scale=3, frontier_pruning="none", complete=True, plan_sha256=plan["sha256"],
                          rows=[dict(entrance=t, upper_num=unit//80, prices_sha256=prices, selectors=2)
                                for t in checker.TYPES])
            tube = dict(mask=spec["mask"], selectors=[
                dict(entrance=t, site=a, parent=b, closed=c, target=d)
                for t in checker.TYPES for (a, b, c, d), _ in terms])
            cells = [{}, dict(lo=str(p), hi="409/1000", rows=[dict(scale="6/5")]*4)]

            def budget():
                return dict(sources=[plan, source("report", report)], rows=[
                    dict(prices=["0", "2"], ratio=str(Q(r["upper_num"], unit)/known)) for r in report["rows"]])

            good = budget()
            checker.check_extra(good, tube, cells, data)
            for change in (dict(prices=["1", "2"]), dict(prices=["0", "-2"]), dict(ratio="1")):
                modified = [*good["rows"][:-1], good["rows"][-1] | change]
                with self.assertRaises(AssertionError):
                    checker.check_extra(dict(good, rows=modified), tube, cells, data)
            with self.assertRaises(AssertionError):
                checker.check_extra(good, dict(tube, selectors=tube["selectors"][::-1]), cells, data)
            for bad in (unit//100, unit//50):
                # Rehash the source and update its ratio. The first budget
                # is too small, the second exceeds the capacity proof.
                report["rows"][-1]["upper_num"] = bad
                with self.assertRaises(AssertionError):
                    checker.check_extra(budget(), tube, cells, data)
            with self.assertRaises(AssertionError):
                checker.check_extra(good, tube, cells, data)

    def test_reject_modified_reciprocal_and_direction(self):
        for q, n in ((Q(543, 500), 4040344218247), (Q(541, 500), 4229518344209)):
            check_endpoint(q, Q(n, 10**12))
            for change in (-1, 1, Q(1, 2)):
                with self.assertRaises(AssertionError):
                    check_endpoint(q, (n+Q(change))/10**12)
        ends = {"z": ["parent"]}
        low = (None, None, {("z", 0): Q(1, 10)}, {("z", 0): Q(2)}, Q(1, 10))
        high = (None, None, {("z", 0): Q(1, 8)}, {("z", 0): Q(3)}, Q(1, 4))
        args = (ends, {}, low, high, Q(201, 500), Q(101, 250))
        self.assertEqual(direction(*args, Q(4, 3))[0]["z", 0], Q(2, 15))
        for scale in (Q(), Q(4, 3)+Q(1, 10**12)):
            with self.assertRaises(AssertionError):
                direction(*args, scale)

    def test_budget_and_rounding(self):
        m = [Q(1, 4), Q(1, 3), Q(1, 10)]
        fixed = [(Q(1, 16), Q(3)), (Q(1, 2), Q(4)), (Q(1, 8), Q(2))]
        for rem in map(Q, ("1/7", "3/4", "1", "4")):
            scaled, r = expand(m, fixed, rem)
            self.assertEqual(scaled, [r*x for x in m])

            def cost(u):
                return sum(b*max(0, u*x-a) for x, (a, b) in zip(m, fixed, strict=True))

            self.assertLessEqual(cost(r), rem)
            self.assertGreater(cost(r+Q(1, 100000)), rem)
        with self.assertRaises(ValueError):
            expand(m, fixed, Q(-1))

    def test_detours_against_actual_linear_choices(self):
        lo, hi = Q(101, 250), Q(409, 1000)
        q = Q(541, 500)
        # Use different signed height shifts and different preferred orders.
        for x, y, depth in product((Q(1, 4), Q(3)), (Q(1, 3), Q(4)), (None, 3)):
            group = (0, 0, ("T", ((3, 4, x), (4, -4, y)), ((1, -2, y), (2, 1, x))))
            first = lo*q**-2*y, lo*q*x
            far = lo**2*q**4*x, lo**2*q**-4*y
            bound = detour(first, far, lo, hi, hi**depth if depth else None)
            for s in (lo, (lo+hi)/2, hi):
                chance = s**depth if depth else Q()
                direct = min(sum(a for _, a in z) for z in closed_options(group, s, q, chance)) if depth else 1-s
                pair = min(sum(a for _, a in z) for z in pair_options(group, 1, q, s))
                t = tuple(v*s/lo for v in first)
                f = tuple(v*(s/lo)**2 for v in far)
                old = (1-discount(s))*min(s-s**3, s*(1-s)*(two_starts(t, f, s, s)+s*t[1]))
                exact = direct, (1-s*chance)*min(pair, old)
                self.assertEqual(exact, detour(t, f, s, s, chance if depth else None))
                self.assertTrue(all(a <= b for a, b in zip(bound, exact, strict=True)))


if __name__ == "__main__":
    unittest.main()
