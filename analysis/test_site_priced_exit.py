"""Checks for preweighted exit rows and for the direct-test obstruction."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from site_exit_obstruction import subsolution
from site_exit_tubes import calculate
import site_price_transfer as transfer
from site_replay_audit import digest, priced_sources, remainder_sources
from site_priced_exit import PLAN, checked, combine, pair_sum, propose, reconstruct, save, sweep
from site_strip_certify import SCALE
from test_site_certify import enumerate_exits


def plan(family, p, mask):
    return dict(method=PLAN, family=family, p=str(p), mask=list(mask), tilt="11/10",
                weights=["12", "11", "9", "8"], multiplier=[975, 1113, 1100, 1205],
                parent_dual=[[] for _ in range(4)])


class PriceTests(unittest.TestCase):
    @unittest.skipUnless(os.getenv("SITE_EXIT_REPLAY_EXE") and os.getenv("SITE_CLIQUE_EXE"),
                         "compiled integer and pair backends")
    def test_mixed_t_budget_two_engines_and_selector_order(self):
        from site_induced_exit import CLUSTER_RULE, certify
        from site_priced_exit import support
        from site_triangle_check import price_budgets
        import site_tube_interpolation as interp

        p, q, fraction = Q(2, 5), Q(41, 40), Q(4, 5)
        mask = (5, -5, 7)
        exe = Path(os.environ["SITE_CLIQUE_EXE"])
        cap = 300000
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            d = Path(tmp)
            src, a, b = [d/name for name in ("plan", "pair", "integer")]
            spec = plan("T", str(p), mask)
            save(src, spec)
            evidence = {}
            for i, (dest, engine, binary) in enumerate(((a, "pair", exe),
                                                       (b, "integer", Path(os.environ["SITE_EXIT_REPLAY_EXE"])))):
                info = sweep(src, dest, engine, cap, binary)
                evidence[dest] = digest(dest), i, dict(engine=engine, family="T", contraction=info["verified"],
                                                        plan=src.as_posix(), plan_sha256=digest(src))
            record, = certify("T", mask, p, q, [9, 8, 6, 5], cap, exe, rule=CLUSTER_RULE,
                              pair_masses=True, cliques=True)["results"].values()
            tube = calculate("T", mask, p, 5, cap, exe, d/"upper")
            sets = [[it for it in tube["selectors"] if it["entrance"] == row["entrance"]]
                    for row in record["rows"]]
            _, laws, source = support(dict(record, family="T"), tube, [Q(500)]*4)
            args = fraction, src, a, b
            proof, budgets = interp.mixed_prices(record, tube, *args)
            part, limits, costs = price_budgets(record, tube, proof, sets, source)
            self.assertEqual(part, fraction)
            for i, (limit, prices) in enumerate(budgets):
                self.assertEqual(prices, costs[i])
                raw = Q(record["rows"][i]["weight_upper_num"], SCALE)
                self.assertEqual(limit, (1-part)*raw+part*limits[i])
            self.assertEqual(remainder_sources(proof, lambda path, _: evidence[path]), 2)
            with self.assertRaisesRegex(ValueError, "unmatched T"):
                remainder_sources(proof, lambda path, sha: (sha, 1, evidence[path][2]))
            with self.assertRaisesRegex(ValueError, "matching T"):
                interp.mixed_prices(record, tube, fraction, src, b, a)
            for invalid in (0, 1, Q(101, 100)):
                with self.assertRaises(ValueError):
                    interp.mixed_prices(record, tube, invalid, src, a, b)
            with self.assertRaisesRegex(ValueError, "ordering"):
                interp.mixed_prices(record, dict(tube, selectors=tube["selectors"][::-1]), *args)
            with self.assertRaises(AssertionError):
                price_budgets(record, tube, proof, [row[::-1] for row in sets], source)
            lower = d/"lower"
            calculate("T", mask, Q(39, 100), 5, cap, exe, lower)
            prep = interp.prepare_tails(record, [lower, d/"upper"], tube, mixture=args)
            _, rest, moved, witness = interp.tails_image(record, Q(401, 1000), prep)
            self.assertEqual(witness["priced_remainder"], proof)
            for law, new, row, rem in zip(laws, moved, costs, rest, strict=True):
                self.assertGreater(rem, 0)
                for u, v, slope in zip(law.base, row, new.slopes(), strict=True):
                    self.assertEqual(slope*((1-fraction)*u+fraction*v), u)
            data = json.loads(b.read_bytes())
            data["rows"][0]["upper_num"] -= 1
            b.write_text(json.dumps(data))
            proof["sources"][2]["sha256"] = digest(b)
            with self.assertRaises(AssertionError):
                price_budgets(record, tube, proof, sets, source)
            with self.assertRaisesRegex(ValueError, "checkpoint"):
                interp.mixed_prices(record, tube, *args)

    def test_price_comparison_covers_zero_charges(self):
        def example(values):
            return [(0, None, ["a", "b", "c"], values)]*4
        a, b = example([0, 7, 9]), example([0, 8, 10])
        upper = [Q(4, 5)]*4
        result = transfer.domination(a, b, upper)
        self.assertEqual(result[0]["factor"], "8/7")
        self.assertEqual(result[-1]["upper"], "32/35")
        with self.assertRaisesRegex(ValueError, "uncovered"):
            transfer.domination(a, example([Q(1, 10**18), 1, 1]), upper)
        with self.assertRaisesRegex(ValueError, "empty row"):
            transfer.domination(example([0]*3), example([0]*3), upper)
        original = plan("H", "3/5", (2, -1, 3))
        for change in (dict(p="599/1000"), dict(mask=[2, -1, 4]), dict(family="T")):
            with self.assertRaisesRegex(ValueError, "stay fixed"):
                transfer.compare(original, dict(original, **change), upper)

    def test_direct_test_needs_derivative_and_strict_subsolution(self):
        def entry(h, closed=False):
            return dict(entrance=[0], target=[0], num=SCALE, site=[0, 0, h],
                        closed=[0, 0, 0] if closed else None)
        values, slopes = subsolution([entry(2, True), entry(-1)], [(0,)], Q(2), [1])
        self.assertEqual(values, [Q(5, 2)])
        self.assertEqual(slopes, [Q(7, 2)])
        for bad in ([entry(1, True)], [entry(-1)]*3):
            with self.assertRaisesRegex(ValueError, "no uniform obstruction"):
                subsolution(bad, [(0,)], Q(2), [1])

    def test_enumerate_triangular_priorities(self):
        p = Q(2, 5)
        proposal = plan("T", p, (2, -1, 2))
        for row in reconstruct(proposal):
            root, graph, entries, costs = row
            charge = {(z, u): w for (z, u, _, _), w in zip(entries, costs, strict=True)}
            def choose(z, reached, charge=charge):
                first = min(reached, key=lambda v: (v[1], -v[2], v[0]))
                return charge[z, first]
            actual = enumerate_exits(graph, root, p, Q(1), grouped=True, factors=choose, last_contact=True)
            upper, _ = pair_sum(proposal, row, None, 10000, None)
            self.assertLessEqual(actual, Q(upper, SCALE))
            self.assertLess(Q(upper, SCALE)-actual, Q(1, 10**23))

    def test_proposal_is_independent_of_tube_bounds_on_replay(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            d = Path(tmp)
            tubes = calculate("T", (3, -2, 4), Q(2, 5), 3, 10000, None, d/"t.json")
            proposal = propose(tubes, Q(11, 10), [Q(1)]*4)
            save(d/"plan.json", proposal)
            (d/"t.json").unlink()
            out = d/"s.json"
            result = sweep(d/"plan.json", out, "python", 10000)
            rows = result["rows"]
            with patch("site_priced_exit.pair_sum", side_effect=AssertionError):
                self.assertEqual(checked(d/"plan.json", out), result)
            out.write_text(json.dumps(dict(result, complete=False, verified=False, rows=rows[:2])))
            with self.assertRaisesRegex(ValueError, "incomplete"):
                checked(d/"plan.json", out)
            self.assertEqual(sweep(d/"plan.json", out, "python", 10000), result)
            rows[0]["upper_num"] -= 1
            out.write_text(json.dumps(result))
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                checked(d/"plan.json", out)
            proposal["parent_dual"][0].append(["branch", 0, 0, 0, 10**18])
            with self.assertRaises(ValueError):
                reconstruct(proposal)

    @unittest.skipUnless(os.getenv("SITE_EXIT_REPLAY_EXE") and os.getenv("SITE_CLIQUE_EXE"),
                         "compiled integer and pair backends")
    def test_two_encodings_and_rate_units(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            d = Path(tmp)
            pairs = []
            for family, p, mask in [("H", "3/5", (6, -4, 8)), ("T", "2/5", (5, -4, 8))]:
                spec = plan(family, p, mask)
                spec.update(tilt="101/100", weights=["1"]*4, multiplier=[100]*4)
                proposal, a, b = (d/(family+name) for name in (".json", "_a.json", "_b.json"))
                save(proposal, spec)
                pairs.append([proposal, a, b])
                for dest, engine, key in [(a, "pair", "SITE_CLIQUE_EXE"),
                                          (b, "integer", "SITE_EXIT_REPLAY_EXE")]:
                    result = sweep(proposal, dest, engine, 100000, Path(os.environ[key]))
                    self.assertEqual(result, checked(proposal, dest))
                    self.assertTrue(result["verified"])
            result = combine(pairs)
            self.assertEqual(result["upper_exact"], "1/log(101/100)")
            self.assertEqual(result["pairs"]["T"]["exp_rate"], str(Q(101, 100)**3))
            entries = {}
            for f, (src, first, second) in zip("HT", pairs, strict=True):
                for path, engine in ((first, "pair"), (second, "integer")):
                    entries[path] = (digest(path), len(entries)+1,
                                     dict(plan=src.as_posix(), plan_sha256=digest(src),
                                          engine=engine, family=f, contraction=True))

            def evidence(path, sha):
                self.assertEqual(sha, entries[path][0])
                return entries[path]
            self.assertEqual(priced_sources(result, evidence), 4)
            with self.assertRaisesRegex(ValueError, "unmatched price"):
                priced_sources(result, lambda path, sha: (sha, 1, entries[path][2]))
            with self.assertRaisesRegex(ValueError, "different priced upper"):
                transfer.verify_upper(dict(result, upper="1"))
            offers = []
            for src, primary, secondary in pairs:
                offer = transfer.offer_for(src, primary, [Q(10101, 10000)])
                proposal = d/f"new_{offer['family']}.json"
                save(proposal, offer)
                offers.append([src, primary, secondary, proposal])
                data = checked(src, primary)
                upper = [Q(row["upper_num"], data["scale"]) for row in data["rows"]]
                comparison = transfer.compare(json.loads(src.read_bytes()), offer, upper)
                for row, bound in zip(reconstruct(offer), comparison, strict=True):
                    num, _ = pair_sum(offer, row, Path(os.environ["SITE_CLIQUE_EXE"]), 100000, None)
                    self.assertLessEqual(Q(num, SCALE), Q(bound["upper"])+Q(1, 10**10))
            with patch("site_price_transfer.propose", side_effect=AssertionError):
                improved = transfer.certify(offers)
                self.assertEqual(transfer.verify(improved), offers)
                self.assertLess(Q(improved["upper"]), Q(result["upper"]))
                with self.assertRaises(ValueError):
                    transfer.verify(dict(improved, upper="1"))
                self.assertEqual(priced_sources(improved, evidence), 4)
                # This small test has real paired sweeps and offers. Stub
                # only the unrelated spectral and sign check of the parent.
                parent = d/"parent.json"
                data = dict(method="site-plane-crossover-cover-v1", verified=True,
                            p_star={"lower": "1/2", "upper": "5/8"},
                            a_star={"lower": "2", "upper": "200"})
                save(parent, data)
                with patch("site_certificate_crosscheck.main") as check_parent:
                    bracket, groups = transfer.join(parent, improved)
                    check_parent.assert_called_once_with(parent)
                    self.assertEqual(groups, offers)
                    self.assertEqual(bracket["certificate_sha256"], digest(parent))
                    self.assertEqual(bracket["a_star"]["lower"], "2")
                    self.assertEqual(bracket["a_star"]["upper"], improved["upper"])
                    self.assertEqual(bracket["p_star"], data["p_star"])
                    damaged = dict(bracket, certificate_sha256="a"*64)
                    with self.assertRaisesRegex(ValueError, "different priced bracket"):
                        transfer.join(parent, improved, saved=damaged)
                    with self.assertRaisesRegex(ValueError, "no strict improvement"):
                        parent.write_text(json.dumps(dict(data, a_star=bracket["a_star"])))
                        transfer.join(parent, improved)
                missing = offers[1][2]
                with patch.dict(entries):
                    entries.pop(missing)
                    with self.assertRaises(KeyError):
                        priced_sources(improved, evidence)
                sha, job, entry = entries[missing]
                with patch.dict(entries, {missing: (sha, job, dict(entry, engine="pair"))}):
                    with self.assertRaisesRegex(ValueError, "unmatched price"):
                        priced_sources(improved, evidence)
                offer_path = offers[0][-1]
                raw = offer_path.read_bytes()
                offer_path.write_bytes(raw+b"\n")
                with self.assertRaisesRegex(ValueError, "different price comparison"):
                    transfer.verify_upper(improved)
                offer_path.write_bytes(raw)
            with self.assertRaises(ValueError):
                transfer.certify([offers[0], [*offers[1][:3], offers[0][-1]]])
            def lower_occupation(plan, report):
                return dict(checked(plan, report), p="1/5")
            with patch("site_priced_exit.checked", side_effect=lower_occupation):
                with self.assertRaisesRegex(ValueError, "occupation sum"):
                    combine(pairs)
            with self.assertRaises(ValueError):
                combine(pairs[:1]*2)
            pairs[0][2] = pairs[0][1]
            with self.assertRaises(ValueError):
                combine(pairs)


if __name__ == "__main__":
    unittest.main()
