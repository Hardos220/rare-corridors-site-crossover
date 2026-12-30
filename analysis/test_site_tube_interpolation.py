"""Finite controls for Hölder extrapolation, pricing and two-sided replay."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from site_exit_tubes import calculate
from site_induced_exit import CLUSTER_RULE, RULE, certify
from site_parent_relations import ParentRow
from site_rim_crosscheck import moment
import site_endpoint_bounds as endpoints
import site_mask_interpolation as masks
from site_outer_crosscheck import lifted_reaches, mask_data
import site_rim_crosscheck as crosscheck
from site_triangle_check import tail_test
import site_tube_interpolation as interp
import site_tube_replay as replay


class InterpolationTests(unittest.TestCase):
    def test_increasing_tails_for_all_four_bit_upsets(self):
        l, p, s = Q(2, 5), Q(17, 40), Q(9, 20)
        # Generate upward-closed subsets recursively, including both constants.
        events = [0, 1]
        for i in range(4):
            events = [a | (b << (1 << i)) for a in events for b in events if a & b == a]
        self.assertEqual(len(events), 168)
        for flags in events:
            def prob(x, flags=flags):
                return sum((x**j.bit_count()*(1-x)**(4-j.bit_count())
                            for j in range(16) if flags >> j & 1), Q())
            lo, hi = prob(l), prob(p)
            line = interp.increasing_bound(4, l, p, s, lo, hi)
            self.assertGreaterEqual(tail_test(4, l, p, s, lo, hi, line), prob(s))
            with self.assertRaises(AssertionError):
                tail_test(4, l, p, s, lo, hi, [*line[:2], line[2]-1])
        for mass in (Q(), Q(1)):
            args = 0, l, p, s, mass, mass
            self.assertEqual(tail_test(*args, interp.increasing_bound(*args)), mass)

    def test_lower_occupation_tubes_bound_full_honeycomb_reaches(self):
        mask = (2, -2, 2)
        # With <=25 sites and p=5/8 the full sweep has no rounding loss.
        l, p = Q(19, 32), Q(5, 8)
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            source = Path(tmp)/"wider"
            low = calculate("H", mask, l, 9, 50000, None, source)
            tube = calculate("H", mask, p, 1, 50000, None, Path(tmp)/"short")
            full = calculate("H", mask, p, 12, 50000, None, Path(tmp)/"full")
            record, = certify("H", mask, p, Q(6, 5), [1]*4, 50000, rule=RULE)["results"].values()
            new, lift = masks.lifted_honeycomb(record, tube, source)
            self.assertEqual(new, lifted_reaches(record, tube, lift))
            self.assertLessEqual(max(r["vertices"] for r in record["rows"]), 25)
            self.assertTrue(any(v["num"] > u["num"] for v, u in zip(new["selectors"], tube["selectors"],
                                                                    strict=True)))
            self.assertTrue(any(n > u["num"] for n, u in zip(lift["lower_num"], low["selectors"], strict=True)))
            for a, b in zip(new["selectors"], full["selectors"], strict=True):
                self.assertLessEqual(a["num"], b["num"])
            for bad in (dict(lift, exponent="1/2"), dict(lift, lower_num=[interp.SCALE]*len(new["selectors"])),
                        dict(lift, sha256="0"*64)):
                with self.assertRaises(AssertionError):
                    lifted_reaches(record, tube, bad)
            with self.assertRaises(ValueError):
                masks.lifted_honeycomb(dict(record, p=str(l)), tube, source)
            low["selectors"][0]["parent"][1] += 1
            source.write_text(json.dumps(low))
            with self.assertRaises(ValueError):
                masks.lifted_honeycomb(record, tube, source)

    def test_full_masks_with_different_prices_and_tube_widths(self):
        # These tiny masks do not need the long rim geometry. Charge each
        # individual selector exactly as in the high endpoint sweep.
        def simple(record, tube, upper):
            kernel, laws = [], []
            for i in range(4):
                entries, _ = masks.masses(record, tube, i)
                kernel.append({(0, 0, None, Q(1), k): Q() for k in range(len(entries))})
                laws.append(ParentRow(tuple(u for u, _ in entries), {}, ()))
            return kernel, laws, {"bridges": []}

        mask = (1, -1, 1)
        l, s, h = Q(3, 8), Q(5, 12), Q(7, 16)
        for family, rule in (("T", CLUSTER_RULE), ("H", RULE)):
            with tempfile.TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
                paths = [Path(tmp)/name for name in ("exit", "tube")]
                low = certify(family, mask, l, Q(11, 10), [9, 11, 10, 8], 5000, rule=rule)
                paths[0].write_text(json.dumps(low))
                calculate(family, mask, l, 3, 5000, None, paths[1])
                high_tube = calculate(family, mask, h, 5, 5000, None, Path(tmp)/"high")
                high, actual = (next(iter(certify(family, mask, p, Q(5, 4), [10, 9, 8, 7],
                                                   5000, rule=rule)["results"].values())) for p in (h, s))
                prep = masks.source(family, high, paths)
                with patch.object(masks, "support", simple):
                    kernel, rem, laws, proof = masks.image(family, high, high_tube, s, prep)
                checked = mask_data(family, high, high_tube, proof)
                for i, (budget, line) in enumerate(checked):
                    self.assertEqual(budget, rem[i])
                    prices = laws[i].base
                    for (x, y), cost, slope, mass in zip(line, prices, laws[i].slopes(),
                                                         kernel[i].values(), strict=True):
                        self.assertEqual((x*cost, y*cost), (mass, slope))
                    bound = sum(kernel[i].values())+budget*max(laws[i].slopes())
                    self.assertGreater(bound, Q(actual["rows"][i]["weight_upper_num"], interp.SCALE))
                for key in ("gain", "powers"):
                    corrupt = json.loads(json.dumps(proof))
                    if key == "gain":
                        corrupt["mask_rows"][0][key] -= 2
                    else:
                        corrupt["mask_rows"][0][key][0] -= 2
                    with self.assertRaises(AssertionError):
                        mask_data(family, high, high_tube, corrupt)
                with self.assertRaisesRegex(ValueError, "incompatible low mask"):
                    masks.source(family, dict(high, mask=dict(high["mask"], top=2)), paths)
                paths[1].write_text("{}")
                with self.assertRaises(AssertionError):
                    mask_data(family, high, high_tube, proof)

    def test_two_local_paths_and_prescribed_closure(self):
        root, parent, skip = (0, 0, 0), (0, 0, 6), (0, -1, 1)
        vertices = [(0, 0, j) for j in range(7)]+[skip, (0, -1, 2), (0, 1, 4), (0, 1, 5)]
        adj = {v: crosscheck.base.neighbours("T", v) & set(vertices) for v in vertices}
        weights = [Q(3, 7), Q(5, 11)]
        entries = [(parent, None, weights[0]), (parent, skip, weights[1])]
        items = [dict(parent=v, closed=c) for v, c, _ in entries]
        layers = endpoints.selector_layers(adj, root, items, weights)
        counts = [Q()]*(len(vertices)+1)
        actual = counts.copy()
        for state in range(1 << len(vertices)):
            opened = {v for j, v in enumerate(vertices) if state >> j & 1}
            if not {root, parent} <= opened:
                continue
            reach = {root}
            for _ in vertices:
                reach |= opened & set().union(*(adj[v] for v in reach))
            for v, c, w in entries:
                if c in opened:
                    continue
                if v in reach:
                    actual[len(opened)] += w
                if all(any((adj[a]-adj[b]-{b}) & opened for a in adj[b] & opened)
                       for b in (v, root)):
                    counts[len(opened)] += w
        self.assertEqual(counts, [Q(v, layers[1]) for v in layers[0]])
        self.assertTrue(all(x <= y for x, y in zip(actual, counts, strict=True)))

        def mean(values, q):
            return sum(x*q**j*(1-q)**(len(vertices)-j) for j, x in enumerate(values))
        p, s = Q(2, 5), Q(5, 12)
        raw = mean(actual, p)
        for budget in (raw, Q(1)):
            cut = endpoints.layer_cut(layers, p, budget)
            high = endpoints.layer_bound(layers, s, *cut)
            self.assertGreaterEqual(high, mean(actual, s))
            num = -(-high*interp.SCALE//1)
            args = set(vertices), root, entries, p, s, budget, cut[0]
            self.assertEqual(crosscheck.check_layer_bound(*args, num), Q(num, interp.SCALE))
            with self.assertRaises(AssertionError):
                crosscheck.check_layer_bound(*args, num-1)
        with self.assertRaisesRegex(ValueError, "overlapping"):
            endpoints.selector_layers(adj, root, [dict(parent=vertices[3], closed=None)], [Q(1)])

    def test_both_directions_on_every_three_bit_event(self):
        p, l, s, h = Q(3, 8), Q(2, 5), Q(17, 40), Q(9, 20)
        a, b, f = interp.likelihood(p, l, h)
        c, d, g = interp.likelihood(l, s, h)
        for mask in range(256):
            def prob(q, mask=mask):
                return sum((q**i.bit_count()*(1-q)**(3-i.bit_count()) for i in range(8)
                            if mask >> i & 1), Q())
            P, L, S, H = map(prob, (p, l, s, h))
            low = interp.root(L**(a+b)/(f**3*H**b) if H else Q(), a, above=False)
            high = interp.root(g**3*L**c*H**d, c+d, above=True)
            self.assertLessEqual(low, P*interp.GRID)
            self.assertGreaterEqual(high, S*interp.GRID)
            self.assertTrue(moment(p, l, h, 3, Q(low, interp.GRID), L, H))
            self.assertTrue(moment(l, s, h, 3, L, Q(high, interp.GRID), H))
            if H:
                self.assertFalse(moment(p, l, h, 3, Q(low+1, interp.GRID), L, H))
                self.assertFalse(moment(l, s, h, 3, L, Q(high-2, interp.GRID), H))

    def test_grid_and_rejected_parameters(self):
        for n in (1, 2, 3, 7, 10, 31, 63, 64):
            for k in (0, 1, 7, interp.GRID//3, interp.GRID):
                x = Q(k, interp.GRID)**n
                self.assertEqual(interp.root(x, n, above=False), k)
                self.assertEqual(interp.root(x, n, above=True), k+1)
        for n in (0, 65):
            with self.assertRaises(ValueError):
                interp.root(Q(1), n, above=False)
        for s in (Q(1, 8), Q(3, 4), Q(129, 512)):
            with self.assertRaises(ValueError):
                interp.likelihood(Q(1, 4), s, Q(1, 2))
        with self.assertRaises(ValueError):
            interp.upper(dict(peak=1, num=2**48), 8, 10)

    def test_mask_decomposition_and_source_checks(self):
        mask = (1, -1, 1)
        p, s, q = Q(3, 8), Q(17, 40), Q(11, 10)
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            paths = [Path(tmp)/name for name in ("left", "right")]
            for path, value in zip(paths, (Q(2, 5), Q(9, 20)), strict=True):
                calculate("T", mask, value, 5, 5000, None, path)
            def full(prob):
                data = certify("T", mask, prob, q, [11, 10, 9, 8], 5000, rule=CLUSTER_RULE)
                return next(iter(data["results"].values()))
            source = full(p)
            prep = interp.prepare(source, paths)
            # A tiny mask needs no exterior discounts. Compare its full raw
            # row with the interpolated sum under unit selector prices.
            def simple(record, tube, upper):
                kernel = [{} for _ in range(4)]
                types = [row["entrance"] for row in record["rows"]]
                for item in tube["selectors"]:
                    row = kernel[types.index(item["entrance"])]
                    row[(0, 0, None, Q(1), len(row))] = Q()
                return kernel, (), {"bridges": []}
            with patch.object(interp, "support", simple):
                kernel, rem, _, _ = interp.image(source, s, prep)
            for k, r, row in zip(kernel, rem, full(s)["rows"], strict=True):
                self.assertGreater(sum(k.values())+r, Q(row["weight_upper_num"], interp.SCALE))
            with self.assertRaisesRegex(ValueError, "higher occupations"):
                interp.prepare(source, paths[::-1])
            changed = json.loads(paths[1].read_bytes())
            changed["selectors"][0]["site"][1] += 1
            paths[1].write_text(json.dumps(changed))
            with self.assertRaisesRegex(ValueError, "invalid selector"):
                interp.prepare(source, paths)

    @unittest.skipUnless(os.getenv("SITE_EXIT_REPLAY_EXE") and os.getenv("SITE_CLIQUE_EXE"),
                         "optional integer and binary64 backends")
    def test_integer_intervals_and_torn_report(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            files = [Path(tmp)/name for name in ("left", "right")]
            out = Path(tmp)/"checks.json"
            for path, value in zip(files, (Q(2, 5), Q(9, 20)), strict=True):
                calculate("T", (1, -1, 1), value, 5, 5000, Path(os.environ["SITE_CLIQUE_EXE"]), path)
            exe = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
            report = replay.replay(files, out, 5000, exe)
            self.assertTrue(report["verified"])
            self.assertEqual(len(report["checks"]), 144)
            self.assertEqual(replay.replay(files, out, 5000), report)
            out.write_text(json.dumps(dict(report, checks=report["checks"][:-2], complete=False, verified=False)))
            with self.assertRaisesRegex(ValueError, "missing"):
                replay.replay(files, out, 5000)
            self.assertEqual(replay.replay(files, out, 5000, exe), report)
            report["checks"][1]["protocol_sha256"] = "00"*32
            out.write_text(json.dumps(report))
            with self.assertRaisesRegex(ValueError, "changed integer"):
                replay.replay(files, out, 5000)


if __name__ == "__main__":
    unittest.main()
