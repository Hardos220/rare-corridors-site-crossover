"""Exact controls for the downward selector transport and its verifier."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from site_certificate_crosscheck import check_chord, row_proof
import site_hex_entropy as hexes
import site_outer_crosscheck as exterior
import site_rim_certificate as rim
import site_rim_crosscheck as check
import site_rim_paircheck as pair
from site_exit_replay import PREDECESSORS, mask_graph
from site_exit_tubes import calculate, checked_refinement
from site_induced_exit import CLUSTER_RULE, RULE, certify
from site_parent_relations import ParentRow, forms, evaluate, parent_witness
from site_selector_power import chord, shifted_kernel
from site_rate_balance import rate_power
from site_strip_certify import SCALE, connection_sum


class SelectorPowerTests(unittest.TestCase):
    def test_complementary_directions_and_parent_digest(self):
        h, t = dict(p="3/5", q="9/8"), dict(p="41/100")
        for s, both_down in ((Q(589, 1000), True), (Q(59, 100), False),
                             (Q(591, 1000), False), (Q(3, 5), True)):
            with self.assertRaisesRegex(ValueError, "invalid transport"):
                rim.at_occupation({}, h, None, t, None, None, s, 0, both_down=both_down)
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp)/"parent.json"
            source.write_text("{}")
            with self.assertRaises(AssertionError):
                pair.verify(dict(verified=True, method=rim.DOWN, certificate=str(source),
                                 certificate_sha256="0"*64))

    def test_turn_orders_require_the_whole_mask(self):
        rows = []
        for key in PREDECESSORS["H"]:
            _, _, adj, _ = mask_graph("H", (6, -6, 6), key)
            hexes.geometry(adj)
            check.verify_turns(set(adj))
            rows.append(dict(entrance=list(key), vertices=len(adj)))
        p, s = Q(599, 1000), Q(149, 250)
        _, e = rate_power(p, s, Q(2))
        record = dict(rate_scale=1, exit_rule=RULE, p=str(p), rows=rows,
                      mask=dict(radius=6, bottom=-6, top=6))
        extra = hexes.increment(record, s, e)
        proof = dict(rule=hexes.RULE, increment=str(extra))
        self.assertEqual(check.verify_entropy(proof, p, s, e), extra)
        with self.assertRaises(AssertionError):
            check.verify_entropy(dict(proof, increment=str(extra+Q(1, 2**22))), p, s, e)
        with self.assertRaises(ValueError):
            hexes.increment(record, Q(59, 100), e)
        for tested, gain in [(Q(591, 1000), 46), (Q(5957, 10000), 47)]:
            _, t = rate_power(p, tested, Q(2))
            inc = hexes.increment(record, tested, t)
            self.assertEqual(inc, Q((t-1)*gain*2**22//(500-gain), 2**22))
            wider = dict(rule=hexes.WIDE, increment=str(inc))
            self.assertEqual(exterior.check_entropy(wider, p, tested, t), inc)
            with self.assertRaises(AssertionError):
                exterior.check_entropy(dict(wider, increment=str(inc+Q(1, 2**22))), p, tested, t)
            with self.assertRaises(AssertionError):
                exterior.check_entropy(dict(wider, rule=hexes.RULE), p, tested, t)
        # A path without a bypass cannot use this extra exponent.
        path = {(0, 0, 0), (1, 0, 0), (0, 1, 0)}
        with self.assertRaises(ValueError):
            hexes.geometry({v: check.base.neighbours("H", v) & path for v in path})
        with self.assertRaises(AssertionError):
            check.verify_turns(path)

    def test_extra_power_bounds_a_finite_connection(self):
        root, _, adj, _ = mask_graph("H", (5, -5, 5), (0, -1))
        hexes.geometry(adj)
        edges = [(u, v) for u in adj for v in adj[u] if u < v]
        target = min(adj, key=lambda v: (v[2], v[1]))
        p, s = Q(599, 1000), Q(149, 250)
        _, e = rate_power(p, s, Q(2))
        extra = Q((e-1)*47*2**22//453, 2**22)

        def upper(q):
            num, _ = connection_sum(sorted(adj), edges, {target: Q(1)}, q,
                                    upper=True, max_states=30000, coordinate=2, root=root)
            return Q(num, SCALE)

        m = upper(p)
        self.assertLess(m, p**6)
        a, b = hexes.chord(m/2, m, p, e, extra)
        self.assertLessEqual(upper(s), (a+b*m/2)/hexes.GRID)
        self.assertLess(a+b*m/2, chord(m, m, e)[0])
        for u in (m/2, m):
            self.assertGreaterEqual((a+b*(u-m/2))*check.base.dyadic_floor(p**6, extra)
                                    * check.base.dyadic_floor(1/u, e+extra), hexes.GRID)

    def test_chord_bounds_including_prescribed_closure(self):
        p = Q(9, 16)
        s, e = Q(27, 64), Q(3, 2)
        for closed, event in product((False, True), range(1 << 8)):
            live = [i for i in range(8) if event >> i & 1]
            if any(i | j not in live for i in live for j in range(8)):
                continue
            # The extra factor x is the mandatory root.
            def probability(x, live=live):
                return x*sum(x**i.bit_count()*(1-x)**(3-i.bit_count()) for i in live)
            m = probability(p)
            for lo in (Q(0), m/2, m):
                base = Q(11, 5)
                rem = base*(m-lo)*(1-p if closed else 1)
                a, b = check_chord(chord(lo, m, e), lo, rem, base, p, s, closed, e)
                self.assertGreaterEqual(a+rem*b/base, probability(s)*(1-s if closed else 1))
                a, b = check_chord(chord(lo, p, e), lo, base, base, p, s, closed, e)
                self.assertGreaterEqual(a+rem*b/base, probability(s)*(1-s if closed else 1))
        with self.assertRaises(ValueError):
            chord(p, p/2, e)
        for bad in ([0, 0], [0, 2**96], [2**96, -1]):
            with self.assertRaises(AssertionError):
                check_chord(bad, p/2, p, Q(1), p, s, True, e)

    def test_peak_price_changes_after_transport(self):
        data = ParentRow((Q(1), Q(1)), {}, (), residual_slopes=(Q(1, 4), Q(2)))
        kernel = {(0, 1, None, Q(1), 0): Q(1, 3), (0, -1, None, Q(1), 1): Q(1, 5)}
        s = Q(2, 5)
        terms = forms(kernel, data, Q(2), Q(3), s)
        self.assertEqual(evaluate([terms], [data], [Q(1, 8)], s, [1], [[]]),
                         [Q(2, 3)+Q(1, 10)+Q(1, 8)])
        for slopes in ((-1, 1), (1,)):
            with self.assertRaises(ValueError):
                data._replace(residual_slopes=slopes).slopes()

    def test_recheck_both_families(self):
        p, s, e = Q(1, 5), Q(19, 100), Q(65, 64)
        q = Q(11, 10)
        for f, rule, mask in (("H", RULE, (5, -3, 5)), ("T", CLUSTER_RULE, (3, -2, 4))):
            with tempfile.TemporaryDirectory() as tmp, patch("builtins.print"):
                a, b = Path(tmp)/"exit", Path(tmp)/"tube"
                r, = certify(f, mask, p, q, [1]*4, 10000, out=a, rule=rule)["results"].values()
                calculate(f, mask, p, 3, 10000, None, b)
                t = json.loads(b.read_bytes())
                _, _, _, _, proof = checked_refinement(
                    a, b, bridges=True, support={}, chains=True, next_steps=True, parent_relations=True,
                    local_paths=True, joint_contacts=True, contact_profiles=True, branch_caps=True)
                kernel, rest, parents, rec = shifted_kernel(f, r, t, s, e)
                rows = [Q(row["weight_upper_num"], SCALE) for row in r["rows"]]
                args = q, kernel, rest, Q(1), s, parents
                witness = rec["selector_witness"] = parent_witness(*args)
                self.assertIsNotNone(witness)
                info = dict(kind="reweighted", proof=proof)
                with patch("site_parent_relations.search", side_effect=AssertionError):
                    self.assertEqual(witness, parent_witness(*args, saved=witness))
                    self.assertEqual(row_proof(f, r, info, rows, rec, down=True), q)
                    if f == "T":
                        original = {key: proof[key] for key in ("tilt", "row_upper")}
                        fixed = dict(from_parent=True, selector_witness=original, exit_occupation=str(p))
                        self.assertEqual(pair.t_rows(r, fixed, info), Q(proof["tilt"]))
                        self.assertEqual(pair.t_rows(r, rec, info), q)
                        for bad in (dict(fixed, exit_occupation="21/100"),
                                    dict(fixed, selector_witness=dict(original, row_upper=["0"]*4)),
                                    dict(fixed, selector_witness=dict(original, tilt="2")),
                                    dict(rec, from_parent=True), dict(rec, exit_occupation=str(p))):
                            with self.assertRaises(AssertionError):
                                pair.t_rows(r, bad, info)
                with self.assertRaises(ValueError):
                    shifted_kernel(f, r, t, s, Q(2))
                with self.assertRaises(AssertionError):
                    row_proof(f, r, info, rows, dict(rec, exponent="2"), down=True)
                rec["chords"][0] = [[0, 0]]*len(rec["chords"][0])
                if f == "T":
                    with self.assertRaises(AssertionError):
                        pair.t_rows(r, rec, info)
                with self.assertRaises(AssertionError):
                    row_proof(f, r, info, rows, rec, down=True)


if __name__ == "__main__":
    unittest.main()
