import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))

import band_tm
import band_tm_nc
from bond_cylinder import CylinderStrip, CylinderTransfer
from interval_perron import certify
from periodic_checks import Cell
from bond_cylinder import primal_and_dual
from site_cylinder import SiteCylinderTransfer
from strip_decay import honeycomb
from bond_cylinder import CylinderStrip
from interval_open_strip import cell_and_transverse_positions, normal_cell
from plane_rate_summary import macroscopic_rho_lower
from site_strip_certify import adjacency, triangular_primitive
from open_strip import OpenStrip


class AlgorithmUpgradeTests(unittest.TestCase):
    def test_normal_strip_edges_in_original_plane(self):
        for family in ("H", "T"):
            cell, advance = normal_cell(family)
            original = honeycomb() if family == "H" else triangular_primitive()
            self.assertEqual(advance, Fraction(2) if family == "H" else Fraction(2, 3))

            def image(i, d, n):
                if family == "T":
                    return 0, -n, d+2*n
                s, o = divmod(i, 2)
                return o, d-(s+o)//2-n, 2*n+s

            for i, edges in enumerate(adjacency(cell)):
                o, x, y = image(i, 0, 0)
                expected = {(v, x+dx, y+dy) for v, dx, dy in adjacency(original)[o]}
                self.assertEqual({image(*edge) for edge in edges}, expected)
                height = image(i, 0, 1)[2] - y
                self.assertEqual(height, advance * (3 if family == "T" else 1))

    def test_normal_strip_conversion_is_outward(self):
        for family in ("H", "T"):
            cell, advance = normal_cell(family)
            strip = OpenStrip(cell, 3)
            ordinary = SiteCylinderTransfer(strip)
            packed = SiteCylinderTransfer(strip, packed=True)
            p = Fraction(3, 5) if family == "H" else Fraction(2, 5)
            d = certify(packed, p)
            self.assertLessEqual(d["rho_lower"], ordinary.rate(float(p)))
            self.assertGreaterEqual(d["rho_upper"], ordinary.rate(float(p)))
            d.update(family=family, frontier_pruning="none",
                     longitudinal_coordinate="normal-period-v1",
                     macroscopic_B_per_period=str(advance), tau_units="per transfer period")
            alpha = Fraction.from_float(macroscopic_rho_lower(d, d["rho_lower"]))
            square = Fraction.from_float(d["rho_lower"]) ** advance.denominator
            self.assertLessEqual(alpha**2, square)
            self.assertGreater((alpha + Fraction(1, 1 << 53))**2, square)
            d["macroscopic_B_per_period"] = "1"
            with self.assertRaises(ValueError):
                macroscopic_rho_lower(d, d["rho_lower"])

    def test_reachable_non_crossing_generator_matches_filter(self):
        for site in (False, True):
            for width in range(1, 7):
                generated = set(band_tm_nc.nc_states(width, site))
                filtered = {
                    state for state in band_tm.states(width, site)
                    if band_tm_nc.noncrossing(state)
                }
                self.assertEqual(generated, filtered)

    def test_interval_perron_contains_finite_transfer_radius(self):
        cell = Cell(dict(
            nv=1, pos=[[0, 0]], T1=[1, 0], T2=[0, 1],
            vertex_configs=[[4] * 4],
            edges=[(0, 0, 1, 0), (0, 0, 0, 1)],
        ))
        primal, _ = primal_and_dual(cell)
        transfer = CylinderTransfer(CylinderStrip(primal, 2))
        p = Fraction(37, 100)
        certificate = certify(transfer, p)
        rho = transfer.rate(float(p))
        self.assertLessEqual(certificate["rho_lower"], rho)
        self.assertGreaterEqual(certificate["rho_upper"], rho)
        self.assertLess(certificate["rho_upper"] - certificate["rho_lower"], 1e-8)

    def test_interval_perron_accepts_site_transfer(self):
        transfer = SiteCylinderTransfer(CylinderStrip(honeycomb(), 1))
        certificate = certify(transfer, Fraction(59, 100))
        self.assertLessEqual(certificate["rho_lower"],
                             transfer.rate(0.59))
        self.assertGreaterEqual(certificate["rho_upper"],
                                transfer.rate(0.59))

    def test_interval_perron_rejects_nonfinite_test_vector(self):
        transfer = SiteCylinderTransfer(CylinderStrip(honeycomb(), 1))
        with self.assertRaises(ArithmeticError):
            certify(transfer, Fraction(59, 100),
                    vector=np.full(transfer.size, np.nan))

    def test_open_planar_frontier_permutation_preserves_rate(self):
        cell, positions = cell_and_transverse_positions("H")
        strip = OpenStrip(cell, 3, positions)
        full = SiteCylinderTransfer(strip)
        planar = SiteCylinderTransfer(strip, planar_frontier=True)
        self.assertAlmostEqual(full.rate(0.59), planar.rate(0.59), places=12)

    def test_open_triangular_frontier_permutation_preserves_rate(self):
        cell, positions = cell_and_transverse_positions("T")
        strip = OpenStrip(cell, 2, positions)
        full = SiteCylinderTransfer(strip)
        planar = SiteCylinderTransfer(strip, planar_frontier=True)
        self.assertAlmostEqual(full.rate(0.41), planar.rate(0.41), places=12)

    def test_packed_site_transfer_matches_tuple_transfer(self):
        for family, probability in (("H", 0.59), ("T", 0.41)):
            cell, positions = cell_and_transverse_positions(family)
            strip = OpenStrip(cell, 2, positions)
            ordinary = SiteCylinderTransfer(
                strip, planar_frontier=True)
            packed = SiteCylinderTransfer(
                strip, planar_frontier=True, packed=True)
            self.assertEqual(ordinary.size, packed.size)
            self.assertEqual(ordinary.total_states, packed.total_states)
            self.assertAlmostEqual(
                ordinary.rate(probability), packed.rate(probability),
                places=12)

    def test_packed_site_checkpoint_is_reusable(self):
        cell, positions = cell_and_transverse_positions("H")
        strip = OpenStrip(cell, 2, positions)
        with tempfile.TemporaryDirectory() as temporary:
            checkpoint = Path(temporary) / "compile.pkl"
            with self.assertRaises(ValueError):
                SiteCylinderTransfer(
                    strip, max_states=10, planar_frontier=True, packed=True,
                    checkpoint_path=checkpoint)
            self.assertTrue(checkpoint.exists())
            resumed = SiteCylinderTransfer(
                strip, planar_frontier=True, packed=True,
                checkpoint_path=checkpoint)
            fresh = SiteCylinderTransfer(
                strip, planar_frontier=True, packed=True)
            self.assertEqual(resumed.total_states, fresh.total_states)
            self.assertEqual(resumed.size, fresh.size)

    def test_cylinder_planar_permutation_preserves_rate(self):
        cell, positions = cell_and_transverse_positions("H")
        full = SiteCylinderTransfer(CylinderStrip(cell, 3, positions))
        planar = SiteCylinderTransfer(
            CylinderStrip(cell, 3, positions), planar_frontier=True)
        self.assertAlmostEqual(full.rate(0.59), planar.rate(0.59), places=12)



if __name__ == "__main__":
    unittest.main()
