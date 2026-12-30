"""Controls for the second state encoding and fixed-point quotient replay."""
from contextlib import redirect_stdout
from fractions import Fraction
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from site_cover import compile_tables, geometry, main as produce
from site_cover_replay import (GRID, checked_steps, load_backend, main as check_batch, replay, table_index,
                                verify_graph)


class ReplayTests(unittest.TestCase):
    @unittest.skipUnless(os.getenv("SITE_GRAPH_EXE") and os.getenv("SITE_REPLAY_LIB"),
                         "optional graph compiler and independent checker")
    def test_three_word_future_keys(self):
        self.check_high_edge(19)

    @unittest.skipUnless(os.getenv("SITE_GRAPH_EXE") and os.getenv("SITE_REPLAY_LIB"),
                         "optional wide graph compiler and checker")
    def test_five_word_future_keys_and_compressed_restart(self):
        self.check_high_edge(24)

    def check_high_edge(self, n):
        # Two shifts empty the last pair of future positions. A third
        # removes the first wire and the fourth can add the final pair.
        left, fixed = list(range(n-1)), list(range(1, n))
        steps = [[n, n, keep, adj, [0]*n] for keep, adj in
                 [(left, 0), (left, 0), (fixed, 0), (fixed, 3 << (n-2))]]
        specs = [np.array([a, b, *image, adj, *physical], dtype="<u4")
                 for a, b, image, adj, physical in steps]
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            root = Path(tmp)
            backend = Path(os.environ["SITE_GRAPH_EXE"])
            sig = f"synthetic{n}"
            if n == 24:
                with self.assertRaises(subprocess.CalledProcessError):
                    compile_tables(steps, sig, backend, root, 3)
                prefix, = root.glob("*.build/prefix")
                self.assertEqual(prefix.read_text().splitlines()[0], "5 4")
                for name in ("1.keys", "0.edges"):
                    with (prefix.parent/name).open("ab") as stream:
                        stream.write(b"incomplete")
            tables = compile_tables(steps, sig, backend, root, 100000)
            table, = root.glob("*.tables")
            data = dict(total_states=sum(map(len, tables)), states=len(tables[0]))
            offsets, sizes = table_index(table, len(steps), data)
            lib = load_backend(Path(os.environ["SITE_REPLAY_LIB"]))
            verify_graph(lib, specs, table, offsets, sizes, root/"relabel", graph=True)
            words = np.fromfile(root/"relabel"/"0.keys", dtype="<u8").reshape((-1, 5 if n == 24 else 4))
            high = n*(n+1)//2-2
            self.assertTrue(np.any(words[:, high//64] & (1 << (high % 64))))
            if n == 24:
                size = sum(p.stat().st_size for p in prefix.parent.glob("*.keys"))
                self.assertLess(size, data["total_states"]*40)
                compile_tables(steps, sig, backend, root/"clean", 100000, release_scratch=True)
                fresh, = (root/"clean").glob("*.tables")
                self.assertEqual(table.read_bytes(), fresh.read_bytes())
                self.assertFalse(list((root/"clean").glob("*.build/*.keys")))

    def test_independent_cut_geometry(self):
        for family, width in (("H", 11), ("T", 8), ("H", 13), ("T", 9)):
            for cliques in (False, True):
                if family == "H" and width == 13 and not cliques:
                    continue  # flat cut exceeds the label limit
                steps, _ = checked_steps(family, width, cliques)
                self.assertEqual(len(steps), width*(2 if family == "H" else 1))
        for family, width in (("H", 14), ("H", 15), ("T", 10), ("T", 11), ("T", 12)):
            specs, _ = checked_steps(family, width, False, graph=True)
            self.assertEqual(max(step[0] for step in specs), width+1 if family == "H" else 2*width)
        with self.assertRaises(ValueError):
            geometry("T", 13, graph=True)

    @unittest.skipUnless(os.getenv("SITE_GRAPH_EXE") and os.getenv("SITE_REPLAY_LIB"),
                         "optional future-graph compiler and checker")
    def test_graph_elimination_and_partial_append(self):
        exe = Path(os.environ["SITE_GRAPH_EXE"])
        lib = load_backend(Path(os.environ["SITE_REPLAY_LIB"]))
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            root = Path(tmp)
            for f, w in (("H", 5), ("T", 5)):
                steps, _, sig = geometry(f, w, graph=True)
                cache = root/"cache"
                with self.assertRaises(subprocess.CalledProcessError):
                    compile_tables(steps, sig, exe, cache, 85)
                prefix, = cache.glob(sig[:24]+"*.build/prefix")
                # Uncommitted writes after the last atomic checkpoint.
                for file in (prefix.parent/"0.edges", prefix.parent/"1.keys"):
                    with file.open("ab") as stream:
                        stream.write(b"torn append")
                tables = compile_tables(steps, sig, exe, cache, 50000)
                old, _, signature = geometry(f, w, cliques=f == "H")
                original = compile_tables(old, signature, exe, cache, 50000)
                self.assertLess(sum(map(len, tables)), sum(map(len, original)))
                # Integer recursions, including phases after the cut changes.
                for a in (2, 3):
                    def counts(ts, a=a):
                        x = [1]*len(ts[0])
                        for _ in range(7):
                            for t in reversed(ts):
                                x.append(0)
                                x = [a*x[i]+(5-a)*x[j] for i, j in t.tolist()]
                            yield x[0]
                    self.assertEqual(list(counts(tables)), list(counts(original)))
                args = ["cover", f, str(w), "2/5", "--max-states", "50000", "--graph",
                        "--backend", str(exe), "--out", str(root/(f+".json"))]
                with patch("sys.argv", args):
                    produce()
                path = root/(f+"_2_5.json")
                replayed = replay(lib, path, root/"independent")
                self.assertEqual(replayed["total_states"], sum(map(len, tables)))
                report = root/(f+"-check.json")
                args = ["check", str(path), "--out", str(report), "--release-scratch",
                        "--backend", os.environ["SITE_REPLAY_LIB"]]
                with patch("sys.argv", args):
                    check_batch()
                self.assertEqual(json.loads(report.read_bytes())["checks"], [replayed])
                self.assertFalse(list(report.with_suffix(".work").glob("*/*.keys")))
                table, = cache.glob(sig[:24]+"*.tables")
                bad = root/"changed.tables"
                raw = bytearray(table.read_bytes())
                raw[4:8] = b"\xff"*4
                bad.write_bytes(raw)
                with self.assertRaisesRegex(ValueError, "wrong transition"):
                    replay(lib, path, root/"independent", table=bad)

    @unittest.skipUnless(os.getenv("SITE_REPLAY_LIB"), "optional integer checker")
    def test_large_integer_numerators_and_death(self):
        lib = load_backend(Path(os.environ["SITE_REPLAY_LIB"]))
        x = np.array([[GRID, GRID], [GRID//3, GRID//3+1]], dtype="<u8")
        dead = 2**32-1
        edges = np.array([[0, 1], [dead, 0], [1, dead], [dead, dead]], dtype="<u4")
        p = Fraction(2**63+21, 2**64-1)
        out = np.empty((len(edges), 2), dtype="<u8")
        self.assertEqual(0, lib.integer_phase(x.ctypes.data, len(x), edges.ctypes.data,
                                              len(edges), out.ctypes.data, p.numerator,
                                              p.denominator))
        for i, (left, right) in enumerate(edges):
            for j in (0, 1):
                a, b = (0 if k == dead else int(x[k,j]) for k in (left, right))
                exact = (1-p)*a + p*b
                self.assertEqual(out[i,j], -(-exact // 1) if j else exact // 1)

    @unittest.skipUnless(os.getenv("SITE_REPLAY_LIB") and os.getenv("SITE_COVER_EXE"),
                         "optional quotient compiler and checker")
    def test_relabel_resume_and_reject_forged_tables(self):
        lib = load_backend(Path(os.environ["SITE_REPLAY_LIB"]))
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            root = Path(tmp)
            for family, cliques in (("H", False), ("T", True)):
                args = ["produce", family, "4", "2/5", "--max-states", "20000", "--backend",
                        os.environ["SITE_COVER_EXE"], "--out", str(root/(family+".json"))]
                with patch("sys.argv", args + (["--cliques"] if cliques else [])):
                    produce()
                path = root/(family+"_2_5.json")
                saved = json.loads(path.read_bytes())
                cache = root/"check"
                stop = root/"stop"
                stop.touch()
                with patch.dict(os.environ, RMQ_STOP_FILE=str(stop)):
                    with self.assertRaises(InterruptedError):
                        replay(lib, path, cache)
                result = replay(lib, path, cache)
                self.assertEqual(result["branches"], 2*saved["total_states"])
                self.assertGreaterEqual(min(result["min_cross_product_slack"]), 0)
                self.assertEqual(replay(lib, path, root/"fresh"), result)
                table, = (root/"cache").glob(saved["geometry_sha256"][:24]+"*.tables")
                # Swap the two non-identical transitions of the wired state.
                raw = table.read_bytes()
                bad = root/"bad.tables"
                bad.write_bytes(raw[:4]+raw[8:12]+raw[4:8]+raw[12:])
                with self.assertRaisesRegex(ValueError, "wrong transition"):
                    replay(lib, path, cache, table=bad)
                a = (saved["rho_lower"]+saved["rho_upper"])/2
                saved.update(rho_lower=a, rho_lower_hex=a.hex())
                path.write_text(json.dumps(saved))
                with self.assertRaisesRegex(ValueError, "Collatz"):
                    replay(lib, path, cache)


if __name__ == "__main__":
    unittest.main()
