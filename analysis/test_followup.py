"""Lightweight checks for the follow-up transfer and scaling diagnostics.

Run from the repository root: python -m unittest discover -s analysis -p test_followup.py
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import math
from pathlib import Path
import tempfile
import unittest

from bond_cylinder import CylinderStrip, CylinderTransfer, cylinder_root, primal_and_dual
from exactpoly import EXE, counts_from_file, value
from followup_scaling import diagnostics
from host_window import winding_slope
from log_corridors import compare
from periodic_checks import Cell
from stacking_tests import ROOT, partition_counts, stacking_graphs
from strip_decay import triangular_dual
from wrap import Hist
from make_log_corridors import mask, sizes, triangular_subgraph


def square_cell():
    return Cell(dict(nv=1, pos=[[0, 0]], T1=[1, 0], T2=[0, 1],
                     vertex_configs=[[4] * 4], edges=[(0, 0, 1, 0), (0, 0, 0, 1)]))


def triangular_cell():
    return Cell(dict(nv=1, pos=[[0, 0]], T1=[1, 0], T2=[0.5, math.sqrt(3) / 2],
                     vertex_configs=[[3] * 6],
                     edges=[(0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 1, -1)]))


def clusters(edges, starting):
    adj = defaultdict(list)
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    seen = set(starting)
    pending = list(seen)
    while pending:
        for v in adj[pending.pop()]:
            if v not in seen:
                pending.append(v)
                seen.add(v)
    return seen


class TransferTest(unittest.TestCase):
    def test_tiny_cylinder_against_exhaustive_connectivity(self):
        # Independent two-column square cylinder, with two parallel ring bonds per row.
        initial, final = (-2, -1), (2, 3)
        expected_edges = [
            (-2, 0), (-1, 1), (0, 1), (0, 1),
            (0, 2), (1, 3), (2, 3), (2, 3),
        ]
        primal, _ = primal_and_dual(square_cell())
        strip = CylinderStrip(primal, 2)
        self.assertEqual(Counter(strip.edges_through(2)), Counter(expected_edges))
        self.assertEqual(tuple(strip.initial), initial)
        p = 0.37
        expected = 0.0
        for m in range(len(expected_edges) + 1):
            successes = sum(bool(clusters(opened, initial).intersection(final))
                            for opened in combinations(expected_edges, m))
            expected += successes * p ** m * (1 - p) ** (len(expected_edges) - m)
        self.assertAlmostEqual(CylinderTransfer(strip).survival(p, 2), expected, places=14)

    def test_exact_reference_roots(self):
        for cell, p_expected in [(square_cell(), 0.5), (triangular_cell(), 2 * math.sin(math.pi / 18))]:
            primal, dual = primal_and_dual(cell)
            self.assertEqual(dual[0], len(cell.edges) - cell.nv)
            self.assertEqual(len(dual[1]), len(cell.edges))
            for width in (1, 2, 3):
                with self.subTest(p_expected=p_expected, width=width):
                    a = CylinderTransfer(CylinderStrip(primal, width))
                    b = CylinderTransfer(CylinderStrip(dual, width))
                    root, residual = cylinder_root(a, b)
                    self.assertAlmostEqual(root, p_expected, places=11)
                    self.assertLess(residual, 1e-10)

    def test_displaced_vertex_representative_preserves_cylinder_rates(self):
        source = dict(nv=2, pos=[[0, 0], [1, 0]], T1=[2, 0], T2=[0, 1],
                      vertex_configs=[[4] * 4] * 2,
                      edges=[(0, 1, 0, 0), (1, 0, 1, 0), (0, 0, 0, 1), (1, 1, 0, 1)])
        displaced = dict(source, pos=[[0, 0], [3, 1]],
                         edges=[(0, 1, -1, -1), (1, 0, 2, 1), (0, 0, 0, 1), (1, 1, 0, 1)])
        a, b = (primal_and_dual(Cell(data)) for data in (source, displaced))
        for left, right in zip(a, b):
            c = CylinderTransfer(CylinderStrip(left, 2))
            d = CylinderTransfer(CylinderStrip(right, 2))
            self.assertAlmostEqual(c.rate(0.37), d.rate(0.37), places=12)

    @unittest.skipUnless(all((ROOT / "data" / "cells" / f"{tag}.json").exists() for tag in (
        "02__2__eu_4f_4k_2", "03__2_21__eu_4h_4k2_6", "07__2_43__eu_4f2_4h_4k4_4",
    )), "generate the catalog cells for the stacking control")
    def test_cyclic_rotation_preserves_stacking_roots(self):
        estimates = {}
        for word, cell in stacking_graphs(("EESS", "ESSE", "ESES", "SESE")).items():
            op, cl = primal_and_dual(cell)
            primal = CylinderTransfer(CylinderStrip(op, 2), streaming=word in ("ESSE", "SESE"))
            dual = CylinderTransfer(CylinderStrip(cl, 2), streaming=word in ("ESSE", "SESE"))
            estimates[word] = cylinder_root(primal, dual)[0]
        self.assertAlmostEqual(estimates["EESS"], estimates["ESSE"], places=12)
        self.assertAlmostEqual(estimates["ESES"], estimates["SESE"], places=12)

    @unittest.skipUnless(Path(EXE).exists(), "build nz/exact.exe for the exact toroidal control")
    def test_square_torus_sectors(self):
        cell = square_cell()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "square.txt"
            path.write_text(f"{cell.nv} {len(cell.edges)}\n"
                            + "".join("%d %d %d %d\n" % edge for edge in cell.edges),
                            encoding="ascii")
            rows = counts_from_file(path, "bond", 2, 2)
        for occupied, nowrap, cross, other in rows:
            self.assertEqual(nowrap + cross + other, math.comb(8, occupied))
        self.assertEqual(value(rows, Fraction(1, 2)), 0)
        self.assertLess(value(rows, Fraction(1, 3)), 0)
        self.assertGreater(value(rows, Fraction(2, 3)), 0)

    def test_exact_boundary_law_with_parallel_bonds(self):
        # One bond in series with a pair of parallel bonds; do not discard either copy.
        counts = partition_counts([(1, 2), (2, 4), (2, 4)], [1, 4])
        mask = (1 << 4) - 1
        connected = [(counts[0, 0] >> (4 * m)) & mask for m in range(4)]
        disconnected = [(counts[0, 1] >> (4 * m)) & mask for m in range(4)]
        self.assertEqual(connected, [0, 0, 2, 1])
        self.assertEqual(disconnected, [1, 3, 1, 0])


class ScalingTest(unittest.TestCase):
    def test_pure_window_uses_the_derivative_at_the_reference_p(self):
        # The any-wrap and cross-wrap counts are steps at one and three occupied bonds.
        hist = Hist(texts=["# N 3 samples 2\n1 2 2 2 2 0\n3 0 0 0 0 2\n"])
        p = 0.37
        self.assertAlmostEqual(winding_slope(hist, p), 3 * ((1 - p) ** 2 + p ** 2))

    def test_separate_fixed_repeat_series(self):
        ref = {"tri": {"bond": 0.4}}
        rows = [dict(batch="bond", cell=f"tri-host-{n}", mode="bond", lx=str(m), ly=str(m),
                     p_torus=str(0.4 + m * n ** -0.75), err="0.001", slope=str(2 * n ** 0.75))
                for n in (16, 32, 64) for m in (3, 5)]
        result = diagnostics(rows, ref, n_min=16)
        self.assertEqual([r["repeats"] for r in result], [3, 5])
        for series in result:
            self.assertAlmostEqual(series["shift_exponent"], 0.75, places=12)
            self.assertAlmostEqual(series["slope_exponent"], 0.75, places=12)
            self.assertAlmostEqual(series["points"][0]["scaled_shift"], series["repeats"])


class RareCorridorTest(unittest.TestCase):
    def test_dual_decay_is_measured_in_the_same_length_unit(self):
        short = CylinderTransfer(CylinderStrip(triangular_dual(), 2))
        full = CylinderTransfer(CylinderStrip(triangular_dual(primitive=False), 2))
        for p in (0.44, 0.53):
            self.assertAlmostEqual(short.rate(p) ** 3, full.rate(p), places=12)

    def test_complementary_masks_and_counts(self):
        for n, w in ((8, 2), (9, 3), (12, 5)):
            a, b = mask(n, w, "tri"), mask(n, w, "hex")
            self.assertFalse(a & b)
            self.assertEqual(len(a | b), n * n)
            self.assertEqual(len(a), (n - w) ** 2)
            for host, removed in (("tri", a), ("hex", b)):
                nv, edges = triangular_subgraph(n, removed)
                self.assertEqual((nv, len(edges)), sizes(n, w, host))
                self.assertLessEqual(max(sum(abs(e[i]) for e in edges) for i in (2, 3)), 4 * n)

    def test_gap_sign_uses_matched_hosts_and_torus(self):
        vals = dict(batch="log-pilot", mode="bond", partner="-", lx=3, ly=3, err=0.0001, samples=100)
        tri = dict(vals, cell="corr-tri-n0032-w002", p_torus=0.53)
        hexagonal = dict(vals, cell="corr-hex-n0032-w002", p_torus=0.47)
        comparison, = compare([tri, hexagonal])
        self.assertAlmostEqual(comparison["delta"], -0.06)
        self.assertAlmostEqual(comparison["err_delta"], math.sqrt(2) * 0.0001)


if __name__ == "__main__":
    unittest.main()
