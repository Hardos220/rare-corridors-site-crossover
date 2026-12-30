"""Small exact controls for change of occupation in the plane comparison."""
from fractions import Fraction as Q
from itertools import product
import json
from math import comb
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from site_certificate_crosscheck import base_survival
from site_cover_bracket import endpoint, main as bracket_main
from site_exit_tubes import calculate, selector_bounds
from site_induced_exit import CLUSTER_RULE, RULE, certify, entrance_types, row_graph
from site_occupation_shift import (best_secant, binomial_terms, cover_cut, cover_secant,
                                   row_cuts, separated_tilt, split,
                                   transported_cover, transported_row, tube_cuts, tube_image)
from site_parent_relations import ParentRow
from site_strip_certify import SCALE
from site_rate_balance import balance_covers, power_floor, rate_power
from test_site_certify import enumerate_exits


class OccupationTests(unittest.TestCase):
    def test_exact_cover_probe_is_available_at_a_shifted_sign(self):
        p, r = Q(83, 200), Q(52, 125)
        a, b = Path("a"), Path("b")
        data = {a: ("T", "g", p, 1, p, p), b: ("T", "g", r, 1, r, r)}
        value, witness = best_secant(data, "T", p, Q(2, 5))
        self.assertEqual(value, p)
        self.assertEqual(witness, dict(lower_source="a", upper_source="a", exponent="0",
                                       period_sites=1, primitive=str(p)))
        self.assertEqual(best_secant(data, "T", p, p), (p, None))
        self.assertEqual(best_secant(data, "T", p, Q(2, 5), direct=False), (Q(2, 5), None))

    def test_separating_tilt_can_exceed_the_first_grid_point(self):
        # One negative-height destination. The minimum separating ratio
        # is just over 0.9, but we need a ratio strictly above 0.94.
        q, rho = Q(5, 4), Q(8, 9)
        key = (0, -1, None, Q(1), 0)
        args = (q, 1, rho, [{key: Q(47, 50)}], [Q()], [{key: Q(1)}])
        kwargs = dict(step_p=Q(3, 5), parents=[ParentRow((1/q,), {}, ())])
        proof = separated_tilt(*args, **kwargs)
        self.assertGreater(Q(proof["ratio"]), Q(47, 50))
        self.assertGreater(Q(proof["tilt"])*rho, 1)
        with patch("site_parent_relations.search", side_effect=AssertionError):
            self.assertEqual(separated_tilt(*args, saved=proof, **kwargs), proof)
            for ratio in (Q(9, 10), Q(20, 21), Q(3)):
                bad = dict(proof, ratio=str(ratio), tilt=str(q*ratio))
                with self.assertRaisesRegex(ValueError, "tilt mismatch"):
                    separated_tilt(*args, saved=bad, **kwargs)

    def test_sign_from_secant_before_shifting(self):
        # A transfer surviving just when a single site opens. Both probes
        # are above the target, so neither can transfer by monotonicity.
        p, r, s = Q(41, 100), Q(42, 100), Q(2, 5)
        a, b = Path("a"), Path("b")
        upper = [("T", p, p**-3, a), ("T", r, r**-3, b)]
        lower = [("H", 1-s, Q(16), Path("h"))]
        intervals = {a: ("T", "same", p, 1, p, p), b: ("T", "same", r, 1, r, r)}
        with self.assertRaisesRegex(ValueError, "no strict sign"):
            endpoint(lower, upper, "H")
        point, sign = endpoint(lower, upper, "H", intervals)
        self.assertEqual(point, 1-s)
        factor = Q(sign["cover_secant"]["primitive"])
        self.assertLessEqual(factor, s)
        self.assertEqual(Q(sign["rho_lower_per_B"]), p**3)
        self.assertEqual(Q(sign["exact_product"]), 16*factor**3)
        self.assertGreater(Q(sign["exact_product"]), 1)
        probes = {"a": (p, p, 3, 1), "b": (r, r, 3, 1)}
        bounds = {"a": (p, "same"), "b": (r, "same")}
        self.assertEqual(base_survival(sign, probes, bounds, True), factor**3)
        with self.assertRaises(AssertionError):
            base_survival(sign, probes, bounds, False)
        with self.assertRaises(AssertionError):
            base_survival(dict(sign, rho_lower_per_B=str(factor**3)), probes, bounds, True)
        for key, value in (("primitive", str(p)), ("exponent", "-1"), ("period_sites", 2),
                           ("lower_source", "b")):
            bad = dict(sign, cover_secant={**sign["cover_secant"], key: value})
            with self.subTest(key=key), self.assertRaises(AssertionError):
                base_survival(bad, probes, bounds, True)
        with self.assertRaises(AssertionError):
            base_survival(sign, probes, dict(bounds, b=(r, "different")), True)
        with self.assertRaisesRegex(ValueError, "no strict sign"):
            endpoint([("H", 1-s, Q(15), Path("h"))], upper, "H", intervals)
        intervals[b] = ("T", "different", r, 1, r, r)
        with self.assertRaisesRegex(ValueError, "no strict sign"):
            endpoint(lower, upper, "H", intervals)

    def test_power_comparison_in_both_directions(self):
        # Enumerate every nonempty increasing event on the three-cube.
        p = Q(2, 5)
        for event in range(1, 1 << 8):
            bits = [i for i in range(8) if (event >> i) & 1]
            if 0 in bits or any(i | j not in bits for i in bits for j in range(8)):
                continue
            def mu(r, bits=bits):
                return sum(r**i.bit_count()*(1-r)**(3-i.bit_count()) for i in bits)
            for s in (Q(7, 20), Q(47, 100)):
                factor = 1/mu(p) if s < p else mu(p)
                bound, exponent = rate_power(p, s, factor)
                self.assertGreaterEqual(bound, factor)
                if s < p:
                    self.assertGreaterEqual(power_floor(p, exponent), s)
                    self.assertLessEqual(bound, 1/mu(s))
                else:
                    self.assertGreaterEqual(power_floor(1/p, exponent), 1/s)
                    self.assertLessEqual(bound, mu(s))
        with self.assertRaises(ValueError):
            power_floor(p, Q(1, 3))
        with self.assertRaises(ValueError):
            rate_power(p, Q(1, 2), Q(6, 5))

    def test_balanced_factor_respects_triangular_scale(self):
        # For one independent site per period, the survival factors are
        # h and (1-h)^3. Use h^2 for H and one site on T to exercise
        # the comparison even when the best point lies outside the grid.
        h, t = Q(29, 50), Q(21, 50)
        data = {Path("H"): ("H", "h", h, 2, h*h, h*h),
                Path("T"): ("T", "t", t, 1, t, t)}
        bound, witness = balance_covers(data, 1000, Q(1, 100))
        x, y = (Q(witness[f]["occupation"]) for f in ("H", "T"))
        self.assertEqual(x+y, 1)
        self.assertLessEqual(1/bound, min(x*x, y**3))
        self.assertEqual(1/bound, min(Q(witness["H"]["primitive"]),
                                      Q(witness["T"]["primitive"])**3))

    def test_tube_split_dominates_actual_shifted_rows(self):
        p, s, q = Q(2, 5), Q(3, 7), Q(7, 6)
        mask, weights = (2, -1, 2), [Q(12), Q(11), Q(9), Q(8)]
        for family, rule in (("H", RULE), ("T", CLUSTER_RULE)):
            cell, types = entrance_types(family, rule)
            record, = certify(family, mask, p, q, weights, 5000, rule=rule)["results"].values()
            upper = [Q(row["weight_upper_num"], SCALE) for row in record["rows"]]
            with tempfile.TemporaryDirectory() as tmp, patch("builtins.print"):
                tubes = calculate(family, mask, p, 3, 10000, None, Path(tmp)/"t.json")
            # Deliberately weaken the lower bounds so that the comparison
            # also needs the independent thinning coins and row residual.
            for i, item in enumerate(tubes["selectors"]):
                item["num"] //= i % 3+1
            support = {}
            selector_bounds(family, record, tubes, upper, support=support)
            prepared = tube_cuts(p, record["rows"], row_cuts(family, record), support)
            fixed, rest, _ = tube_image(s, support, prepared)
            index = {key: i for i, key in enumerate(types)}
            ratios = [Q(2), Q(1), Q(5, 4), Q(4, 5)]
            for i, key in enumerate(types):
                root, _, graph = row_graph(cell, types, key, *mask)
                def weight(z, reached, index=index, ratios=ratios, i=i):
                    j = index[z[0], max(v[2] for v in reached)-z[2]]
                    return weights[j]*ratios[j]/weights[i]
                for t in (Q(99, 100), Q(101, 100)):
                    exact = enumerate_exits(graph, root, s, q*t, grouped=True,
                                            factors=weight, last_contact=True)
                    value = sum(m*t**h*ratios[j] for (j, h), m in fixed[i].items())
                    value += rest[i]*max(t**h*ratios[j] for j, h in fixed[i])
                    self.assertGreaterEqual(value, exact)

    def test_sharp_binomial_bound(self):
        p, target = Q(2, 5), Q(3, 7)
        n = 6
        self.assertEqual([v for j, v in binomial_terms(n, p)],
                         [comb(n, j)*2**j*3**(n-j) for j in range(n, -1, -1)])
        # All deterministic events depending on the number of opens,
        # including events that are not increasing.
        def expectation(x, indicator):
            return sum(comb(n, i)*x**i*(1-x)**(n-i)*y
                       for i, y in enumerate(indicator))
        for event in product((0, 1), repeat=n+1):
            if not any(event):
                continue
            bound = expectation(p, event)
            k, portion = split(n, p, bound, Q(1))
            self.assertEqual(transported_row(n, p, Q(1), k, portion), bound)
            self.assertGreaterEqual(transported_row(n, target, Q(1), k, portion),
                                    expectation(target, event))

    def test_row_transport_against_enumerated_selectors(self):
        p, target, q = Q(1, 4), Q(27, 100), Q(11, 10)
        mask, weights = (2, -1, 2), [12, 11, 9, 8]
        for family, rule in (("H", RULE), ("T", CLUSTER_RULE)):
            cell, types = entrance_types(family, rule)
            record, = certify(family, mask, p, q, weights, 5000, rule=rule)["results"].values()
            factors = dict(zip(types, map(Q, weights), strict=True))
            for key, row, cut in zip(types, record["rows"], row_cuts(family, record), strict=True):
                root, _, graph = row_graph(cell, types, key, *mask)
                def weight(z, reached, factors=factors, key=key):
                    return factors[z[0], max(v[2] for v in reached)-z[2]] / factors[key]
                n, maximum, k, portion = cut
                before = transported_row(n, p, maximum, k, portion)
                self.assertEqual(before, Q(row["weight_upper_num"], SCALE))
                exact = enumerate_exits(graph, root, target, q, grouped=True,
                                        factors=weight, last_contact=True)
                self.assertGreaterEqual(transported_row(n, target, maximum, k, portion), exact)

    def test_cover_cut_and_lower_root(self):
        p, target = Q(2, 5), Q(39, 100)
        for m in (1, 3, 8):
            # A period survives iff at least one site in the period opens.
            alpha = 1-(1-p)**m
            b = cover_cut(m, p, alpha)
            estimate = transported_cover(m, p, alpha, target, b)
            self.assertLessEqual(estimate, 1-(1-target)**m)
            exact_power = alpha**16*(target/p)**b*((1-target)/(1-p))**(16*m-b)
            self.assertLessEqual(estimate**16, exact_power)
            self.assertGreater((estimate+Q(1, 1 << 64))**16, exact_power)
            for n in (1, 4, 8):
                tail = sum(comb(m*n, i)*p**i*(1-p)**(m*n-i)
                           for i in range(n*b//16+1, m*n+1))
                self.assertLess(tail, alpha**n)
        self.assertEqual(cover_cut(1, p, Q(1, 10)), 16)
        with self.assertRaises(ValueError):
            transported_cover(1, p, p, Q(1, 2), 16)

    def test_holder_on_arbitrary_survival_events(self):
        # A scalar one-period operator can use any event on its three bits.
        # This checks both directions, including non-monotone events.
        m = 3
        counts = [sum(bits) for bits in product((0, 1), repeat=m)]
        for event in range(1, 1 << len(counts)):
            def probability(x, event=event):
                return sum(x**k*(1-x)**(m-k) for j, k in enumerate(counts) if event >> j & 1)
            p = Q(2, 5)
            for r, u in ((Q(7, 20), Q(47, 100)), (Q(47, 100), Q(7, 20))):
                b, exp = cover_secant(m, p, probability(p), r, probability(r), u)
                self.assertGreaterEqual(exp, 0)
                self.assertLessEqual(b, probability(u))

    def test_secants_require_identical_quotients(self):
        a, b = Path("a"), Path("b")
        p, r, s = Q(2, 5), Q(39, 100), Q(41, 100)
        # Exactly one fresh site. Survival if and only if it opens.
        intervals = {a: ("T", "same", p, 1, p, p), b: ("T", "same", r, 1, r, r)}
        value, witness = best_secant(intervals, "T", s, p)
        self.assertGreater(value, p)
        self.assertLessEqual(value, s)
        self.assertEqual((witness["lower_source"], witness["upper_source"]), ("a", "b"))
        for family, signature, m in (("H", "same", 1), ("T", "other", 1), ("T", "same", 2)):
            intervals[b] = family, signature, r, m, r, r
            self.assertEqual(best_secant(intervals, "T", s, p), (p, None))

    def test_shifted_comparison_rejects_cutoff_tampering(self):
        # Real finite exits with artificial cover data to exercise the
        # assembly and check paths independently of the quotient compiler.
        with tempfile.TemporaryDirectory() as tmp, patch("builtins.print"):
            root = Path(tmp)
            h, t, hc, tc, cert = (root/name for name in ("h", "t", "hc", "tc", "out"))
            p, q = Q(1, 5), Q(11, 10)
            for f, path, rule in (("H", h, RULE), ("T", t, CLUSTER_RULE)):
                path.write_text(json.dumps(certify(f, (2, -1, 2), p, q, [1]*4,
                                                   10000, rule=rule)))
            for path in (hc, tc):
                path.write_text("synthetic")
            def cover(path, primitive_bounds):
                primitive_bounds[path] = (4, Q(63, 64))
                return (("H", 1-p, Q(63, 64)) if path == hc else
                        ("T", 1-p, Q(63, 64)**3))
            args = ["test", "--exit", str(h), "--exit", str(t), "--cover", str(hc),
                    "--cover", str(tc), "--shift-grid", "10000", "--out", str(cert)]
            with patch("site_cover_bracket.checked_cover", side_effect=cover):
                with patch("sys.argv", args):
                    bracket_main()
                with patch("sys.argv", ["test", "--check", str(cert)]):
                    bracket_main()
                    data = json.loads(cert.read_bytes())
                    self.assertGreater(Q(data["p_star"]["lower"]), p)
                    self.assertLess(Q(data["p_star"]["upper"]), 1-p)
                    data["g_plus"]["extension"]["cutoffs"][0] += 1
                    cert.write_text(json.dumps(data))
                    with self.assertRaisesRegex(ValueError, "mismatch"):
                        bracket_main()


if __name__ == "__main__":
    unittest.main()
