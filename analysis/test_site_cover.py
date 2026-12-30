"""Finite controls for the height-preserving quotient and its interval sweep."""
from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from bond_cylinder import CylinderStrip
from site_certificate_crosscheck import row_proof
from site_cover import (SurvivalStep, backward, checked_cover, clique_geometry, compile_tables, enclose,
                        geometry, main, positive_vector)
from site_cover_bracket import endpoint, replay_source, main as bracket_main
from site_cylinder import SiteCylinderTransfer
from site_induced_exit import CLUSTER_RULE, certify
from site_strip_certify import adjacency, honeycomb, triangular_primitive


class CoverTests(unittest.TestCase):
    @unittest.skipUnless(os.getenv("SITE_APPLY_LIB"), "optional native survival search")
    def test_native_search_matches_original_and_guards_indices(self):
        library = Path(os.environ["SITE_APPLY_LIB"])
        dims = (50, 74, 37, 50)
        rng = np.random.default_rng(20261219)
        tables = [rng.integers(-1, m, size=(n, 2), dtype=np.int32)
                  for n, m in zip(dims, dims[1:])]
        tables[1][0] = -1, -1
        apply = SurvivalStep(tables, library)
        p = Fraction(5909, 10000)
        v = rng.random(dims[0])
        for _ in range(8):
            w = apply(v, p)
            self.assertTrue(np.array_equal(w, backward(tables, v, p)))
            v = w
        for x in (-2, dims[1]):
            tables[0][0, 0] = x
            with self.assertRaisesRegex(ValueError, "transition"):
                apply(v, p)
        with self.assertRaisesRegex(ValueError, "32-bit"):
            SurvivalStep([tables[0].astype(np.int64)], library)

    @unittest.skipUnless(os.getenv("SITE_GRAPH_EXE") and os.getenv("SITE_APPLY_LIB"),
                         "optional native search and graph compiler")
    def test_native_warm_restart_and_enclosure(self):
        exe = Path(os.environ["SITE_GRAPH_EXE"])
        library = Path(os.environ["SITE_APPLY_LIB"])
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            steps, _, sig = geometry("T", 4, graph=True)
            tables = compile_tables(steps, sig, exe, d/"cache", 10000, mapped=True)
            stop = d/"stop"
            stop.touch()
            apply = SurvivalStep(tables, library)
            p = Fraction(2, 5)
            with patch.dict(os.environ, RMQ_STOP_FILE=str(stop)):
                with self.assertRaises(InterruptedError):
                    positive_vector(tables, p, d/"test.npz", apply=apply)
            resumed = positive_vector(tables, p, d/"test.npz", apply=apply)
            self.assertTrue(np.array_equal(resumed, positive_vector(tables, p, d/"old.npz")))
            args = ["cover", "T", "4", "2/5", "401/1000", "--graph", "--max-states", "10000",
                    "--backend", str(exe), "--apply-lib", str(library), "--out", str(d/"test.json")]
            with patch("sys.argv", args), patch("builtins.print"):
                main()
                main()
            _, occupation, _ = checked_cover(d/"test_401_1000.json", tables=tables)
            self.assertEqual(occupation, Fraction(401, 1000))
            del apply, tables  # release the mapped table before Windows unlinks it

    def test_seam_edges_lift_without_changing_height(self):
        for f, cell in (("T", triangular_primitive()), ("H", honeycomb())):
            for width in (2, 3, 4):
                strip = CylinderStrip(cell, width)
                steps, scale, _ = geometry(f, width)
                self.assertEqual(scale, 3 if f == "T" else 1)
                self.assertEqual(len(steps), cell[0]*width)
                # Lift every incidence, including each copy of parallel
                # edges crossing the seam, from several plane translates.
                for i in range(strip.period):
                    o, x = divmod(i, width)
                    received = [i-gap for gap in strip.incoming[i]]
                    sent = [i+gap for j, gaps in enumerate(strip.incoming)
                            for gap in gaps if (j-gap) % strip.period == i]
                    for k in (-1, 0, 1):
                        expected = [(x+k*width+dx) % width + b*width + dy*strip.period
                                    for b, dx, dy in adjacency(cell)[o]]
                        self.assertCountEqual(received + sent, expected)

    def test_directed_products_and_ratios(self):
        tables = [np.array([[0, 1], [-1, 0]]), np.array([[0, 1], [1, 0]])]
        p = Fraction(7, 19)
        v = np.array([1.0, 0.625])
        exact = list(map(Fraction.from_float, v))
        for t in reversed(tables):
            extended = exact + [Fraction()]
            exact = [(1-p)*extended[i] + p*extended[j] for i, j in t]
        for direction, compare in [(0.0, self.assertLessEqual), (np.inf, self.assertGreaterEqual)]:
            image = backward(tables, v, p, direction=direction)
            for x, y in zip(image, exact):
                compare(Fraction.from_float(x), y)
        a, b = enclose(tables, v, p)
        for x, y in zip(exact, v):
            self.assertLessEqual(Fraction.from_float(a), x/Fraction.from_float(y))
            self.assertGreaterEqual(Fraction.from_float(b), x/Fraction.from_float(y))

    def test_sign_needs_strict_separation_and_valid_transfer(self):
        h, t = Path("H"), Path("T")
        lo = [("H", Fraction(3, 5), Fraction(6, 5), h)]
        for r, rate in [(Fraction(41, 100), Fraction(7, 6)),
                        (Fraction(2, 5), Fraction(6, 5))]:
            with self.assertRaises(ValueError):
                endpoint(lo, [("T", r, rate, t)], "H")
        p, record = endpoint(lo, [("T", Fraction(39, 100), Fraction(7, 6), t)], "H")
        self.assertEqual(p, Fraction(3, 5))
        self.assertEqual(record["exact_product"], "36/35")

    def test_bracket_recomputes_two_step_proof_and_file_hashes(self):
        # Use real tiny T rows and synthetic spectral inputs to isolate
        # certificate assembly, arithmetic and tamper detection.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            h, t, hc, tc, cert = [root / n for n in ("h", "t", "hc", "tc", "out")]
            for path in (h, hc, tc):
                path.write_text("sample")
            t.write_text(json.dumps(certify("T", (2, -1, 2), Fraction(1, 5),
                                            Fraction(11, 10), [1, 10, 10, 10],
                                            10000, rule=CLUSTER_RULE)))
            args = ["test", "--exit", str(h), "--two-step", str(t),
                    "--cover", str(hc), "--cover", str(tc), "--out", str(cert)]
            check = ["test", "--check", str(cert)]
            covers = {hc: ("H", Fraction(4, 5), Fraction(4, 5)),
                      tc: ("T", Fraction(2, 5), Fraction(4, 5))}
            with patch("site_cover_bracket.checked_cover", side_effect=covers.__getitem__), \
                    patch("site_cover_bracket.checked_exit",
                          return_value=("H", Fraction(3, 5), Fraction(13, 10), 1)), \
                    patch("builtins.print"):
                with patch("sys.argv", args):
                    bracket_main()
                with patch("sys.argv", check):
                    bracket_main()
                    saved = cert.read_bytes()
                    data = json.loads(saved)
                    self.assertEqual(data["p_star"], {"lower": "3/5", "upper": "4/5"})
                    raw, = json.loads(t.read_bytes())["results"].values()
                    rows = [Fraction(row["weight_upper_num"], raw["scale"]) for row in raw["rows"]]
                    item = data["sources"][t.as_posix()]
                    self.assertEqual(row_proof("T", raw, item, rows), Fraction(11, 10))
                    # Change a path lower bound and recompute the resulting
                    # contraction. A checker of arithmetic alone would accept it.
                    proof = item["proof"]
                    i = rows.index(max(rows))
                    j = next(k for k, x in enumerate(proof["lower_matrix"][i]) if Fraction(x))
                    proof["lower_matrix"][i][j] = str(Fraction(proof["lower_matrix"][i][j])/2)
                    new = sum(Fraction(x)*(max(rows)-y) for x, y in zip(proof["lower_matrix"][i], rows))
                    proof["two_step_upper"][i] = str(rows[i]*max(rows)-new)
                    self.assertLess(Fraction(proof["two_step_upper"][i]), 1)
                    with self.assertRaises(AssertionError):
                        row_proof("T", raw, item, rows)
                    cert.write_text(json.dumps(data))
                    with self.assertRaisesRegex(ValueError, "mismatch"):
                        bracket_main()
                    cert.write_bytes(saved)
                    t.write_bytes(t.read_bytes() + b"\n")
                    with self.assertRaisesRegex(ValueError, "mismatch"):
                        bracket_main()

    @unittest.skipUnless(os.getenv("SITE_COVER_EXE"), "optional quotient compiler")
    def test_clique_survival_against_all_open_subsets(self):
        """Independent breadth-first search through a finite quotient slab."""
        exe = Path(os.environ["SITE_COVER_EXE"])
        with tempfile.TemporaryDirectory() as tmp:
            for family, width, periods, cell in (("H", 3, 2, honeycomb()),
                                                 ("T", 4, 3, triangular_primitive())):
                adj = adjacency(cell)
                def neighbours(v):
                    o, x, y = v
                    return {(u, (x+i) % width, y+j) for u, i, j in adj[o]}

                def level(v):
                    return v[2]+(v[1] if family == "T" else 0)

                sites = [(o, x, y) for o in range(cell[0]) for x in range(width)
                         for y in range(-width, periods) if 0 <= level((o,x,y)) < periods]
                self.assertEqual(len(sites), width*cell[0]*periods)
                past = {u for v in sites for u in neighbours(v) if level(u) < 0}
                # Include any initial sites reaching beyond the entire slab.
                for o in range(cell[0]):
                    for x in range(width):
                        for y in range(-width-2, 0):
                            v = (o, x, y)
                            if level(v) < 0 and any(level(u) >= 0 for u in neighbours(v)):
                                past.add(v)
                initial, _ = clique_geometry(family, width, cell)
                self.assertEqual(set(initial), past)
                graph = {v: neighbours(v) for v in past.union(sites)}
                final = {v for v in graph if any(level(u) >= periods for u in graph[v])}
                count = 0
                for bits in range(1 << len(sites)):
                    opened = {v for j, v in enumerate(sites) if bits & (1 << j)}
                    reached, queue = set(past), list(past)
                    for v in queue:
                        new = (opened & graph[v]) - reached
                        queue.extend(new)
                        reached.update(new)
                    count += bool(final & reached)
                steps, _, sig = geometry(family, width, cliques=True)
                tables = compile_tables(steps, sig, exe, Path(tmp), 10000)
                v = np.ones(len(tables[0]))
                for _ in range(periods):
                    v = backward(tables, v, Fraction(1, 2))
                self.assertEqual(Fraction.from_float(float(v[0])), Fraction(count, 1 << len(sites)))

    @unittest.skipUnless(os.getenv("SITE_COVER_EXE"), "optional quotient compiler")
    def test_clique_transfer_keeps_survival_and_rate(self):
        exe = Path(os.environ["SITE_COVER_EXE"])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for family, width in (("T", 4), ("H", 5)):
                steps, _, sig = geometry(family, width, cliques=True)
                reduced = compile_tables(steps, sig, exe, root, 10000)
                # Keep the same cut, order and incidences, without merging
                # the states which agree on future connectivity.
                full = compile_tables([row[:3] for row in steps], "plain"+sig, exe, root, 10000)
                self.assertLess(sum(map(len, reduced)), sum(map(len, full)))
                # Exact integer powers for the two closed/open multiplicities.
                for a, b in ((2, 3), (3, 2)):
                    def counts(tables):
                        x = [1]*len(tables[0])
                        for _ in range(9):
                            for table in reversed(tables):
                                x.append(0)
                                x = [a*x[i]+b*x[j] for i, j in table]
                            yield x[0]
                    self.assertEqual(list(counts(reduced)), list(counts(full)))
                flat, _, flat_sig = geometry(family, width)
                original = compile_tables(flat, flat_sig, exe, root, 10000)
                p = Fraction(2, 5) if family == "T" else Fraction(3, 5)
                def interval(tables):
                    v = positive_vector(tables, p, root / f"{family}_{len(tables[0])}.npz")
                    return enclose(tables, v, p)
                a, b = interval(original)
                c, d = interval(reduced)
                self.assertLessEqual(max(a, c), min(b, d))

    @unittest.skipUnless(os.getenv("SITE_COVER_EXE"), "optional quotient compiler")
    def test_clique_record_replay_and_layout_rejection(self):
        exe = Path(os.environ["SITE_COVER_EXE"])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = ["site_cover.py", "T", "3", "2/5", "--max-states", "1000", "--cliques",
                    "--out", str(root/"test"), "--backend", str(exe)]
            with patch("sys.argv", args):
                main()
            path = root/"test_2_5.json"
            replay_source(path, dict(kind="cover", sha256="test"), root/"recheck", exe)
            saved = json.loads(path.read_bytes())
            for key, value in (("layout", "flat"), ("vector_hex", []),
                               ("vector_f64le_base64", "")):
                path.write_text(json.dumps({**saved, key: value}))
                with self.assertRaises(ValueError):
                    checked_cover(path)

    @unittest.skipUnless(os.getenv("SITE_COVER_EXE"), "optional quotient compiler")
    def test_unpruned_compiler_and_resume_against_reference(self):
        exe = Path(os.environ["SITE_COVER_EXE"])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for family, cell, width, p in (("T", triangular_primitive(), 4, Fraction(2, 5)),
                                            ("H", honeycomb(), 5, Fraction(3, 5))):
                ref = SiteCylinderTransfer(CylinderStrip(cell, width))
                steps, _, fingerprint = geometry(family, width)
                with self.assertRaises(subprocess.CalledProcessError):
                    compile_tables(steps, fingerprint, exe, root, 32)
                self.assertTrue(list(root.glob("*.partial")))
                tables = compile_tables(steps, fingerprint, exe, root, 10000)
                self.assertEqual(len(tables[0]), ref.size)
                v = np.ones(ref.size)
                for periods in range(1, 8):
                    v = backward(tables, v, p)
                    self.assertAlmostEqual(v[0], ref.survival(float(p), periods), places=13)
                v = positive_vector(tables, p, root / f"{family}.npz")
                a, b = enclose(tables, v, p)
                self.assertLessEqual(a, ref.rate(float(p)))
                self.assertGreaterEqual(b, ref.rate(float(p)))
                self.assertLess(b-a, 1e-8)

    @unittest.skipUnless(os.getenv("SITE_COVER_EXE"), "optional quotient compiler")
    def test_replay_rejects_bad_units_geometry_and_vector(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = ["site_cover.py", "T", "3", "2/5", "--max-states", "1000",
                    "--out", str(root / "tri"), "--backend", os.environ["SITE_COVER_EXE"]]
            with patch("sys.argv", args):
                main()
                main()
            path = root / "tri_2_5.json"
            d = json.loads(path.read_bytes())
            self.assertEqual(checked_cover(path)[2], Fraction.from_float(d["rho_lower"])**3)
            replay = dict(kind="cover", sha256="example")
            exe = Path(os.environ["SITE_COVER_EXE"])
            replay_source(path, replay, root / "independent", exe)
            altered = {**d, "rho_lower": 0.5, "rho_lower_hex": 0.5.hex()}
            path.write_text(json.dumps(altered))
            with self.assertRaisesRegex(ValueError, "replay mismatch"):
                replay_source(path, replay, root / "independent", exe)
            for key, val in [("macroscopic_B_per_period", "1"), ("width", 4),
                             ("frontier_pruning", "nc"), ("topology", "open-planar-strip"),
                             ("max_states", 1), ("total_states", d["states"]),
                             ("vector_hex", []), ("rho_lower_hex", 0.75.hex())]:
                path.write_text(json.dumps({**d, key: val}))
                with self.assertRaises(ValueError):
                    checked_cover(path)

    @unittest.skipUnless(os.getenv("SITE_FRONTIER_EXE"), "optional packed backend")
    def test_replay_rejects_understated_row(self):
        exe = Path(os.environ["SITE_FRONTIER_EXE"])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "sample.json"
            result = certify("T", (2, -2, 2), Fraction(1, 5), Fraction(11, 10),
                             [12, 11, 9, 8], 10000, backend=exe, rule=CLUSTER_RULE)
            path.write_text(json.dumps(result))
            source = dict(kind="exit", sha256="example")
            replay_source(path, source, root / "independent", exe)
            next(iter(result["results"].values()))["rows"][1]["weight_upper_num"] -= 1
            path.write_text(json.dumps(result))
            with self.assertRaisesRegex(ValueError, "recomputed exit"):
                replay_source(path, source, root / "independent", exe)


if __name__ == "__main__":
    unittest.main()
