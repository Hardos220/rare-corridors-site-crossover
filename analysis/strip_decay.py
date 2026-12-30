"""Estimate the logarithmic-corridor crossover independently from pure strips."""

import argparse
from functools import cache
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

from bond_cylinder import CylinderStrip, CylinderTransfer, ordered_cell, primal_and_dual
from periodic_checks import Cell

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "run"))
from make_followup import domain_cell  # noqa: E402

E1 = np.array([1.0, 0.0])
E2 = np.array([0.5, math.sqrt(3) / 2])
A = E1 + E2
B = -E1 + 2 * E2


def triangular_dual(primitive=True):
    """Dual of the unit triangular lattice, wrapped transversely along A."""
    if primitive:
        # One longitudinal step E2 advances the B-coordinate by 1/3.
        # Three steps give 3 E2 = B + A, the same advance with a cyclic relabel.
        positions = [[0.0, 0.0]]
        t2 = E2
        edges = [(0, 0, 1, -1), (0, 0, 0, 1), (0, 0, 1, -2)]
    else:
        positions = np.vstack(([0.0, 0.0], E1, E2))
        t2 = B
        _, edges = domain_cell(1, "triangular")
    n = len(positions)
    triangle = Cell(dict(nv=n, T1=A, T2=t2, pos=positions, edges=edges,
                         vertex_configs=[[3] * 6 for _ in range(n)]))
    if triangle.validity() != "ok":
        raise ValueError("invalid periodic triangular embedding")
    return primal_and_dual(triangle)[1]


def honeycomb():
    # Deleting color zero from the unit triangular lattice leaves unit bonds.
    _, edges = domain_cell(1, "honeycomb")
    return ordered_cell(np.column_stack((A, B)), np.vstack((E1, E2)), edges)


def estimate(h, dual, width, max_states):
    def progress(message):
        print(f"W={width}: {message}", file=sys.stderr, flush=True)

    progress("compiling H")
    direct = CylinderTransfer(CylinderStrip(h, width), max_states, streaming=True, progress=progress)
    progress("compiling T*")
    other = CylinderTransfer(CylinderStrip(dual, width), max_states, streaming=True, progress=progress)

    @cache
    def rates(p):
        # The lattices have different bond lengths/orientations. Both masses
        # below are per unit advance in the same macroscopic B-coordinate.
        return -math.log(direct.rate(p)), -3 * math.log(other.rate(1 - p))

    def difference(p):
        a, b = rates(p)
        return a - b

    progress("matching the decay rates")
    p = float(brentq(difference, 0.4, 0.55, xtol=2e-13))
    tau_h, tau_dual = rates(p)
    return dict(width=width, p=p, tau_h=tau_h, tau_dual=tau_dual,
                a=2 / (tau_h + tau_dual), residual=abs(tau_h - tau_dual),
                states=[direct.total_states, other.total_states])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", type=int, nargs="+", help="circumferences in periods A")
    parser.add_argument("--max-states", type=int, default=12_000_000)
    parser.add_argument("--out", type=Path, help="checkpoint the finite-width estimates in JSON")
    args = parser.parse_args()
    if min(args.widths) < 1 or args.max_states < 1:
        parser.error("widths and --max-states must be positive")
    data = dict(method="periodic-strip-B", widths={})
    if args.out and args.out.exists():
        data = json.loads(args.out.read_text(encoding="utf-8"))
        if data.get("method") != "periodic-strip-B":
            parser.error("existing JSON was created with another method")

    direct, dual = honeycomb(), triangular_dual()
    for width in sorted(set(args.widths)):
        key = str(width)
        if key not in data["widths"]:
            data["widths"][key] = estimate(direct, dual, width, args.max_states)
            if args.out:
                args.out.parent.mkdir(parents=True, exist_ok=True)
                temp = args.out.with_suffix(args.out.suffix + ".tmp")
                temp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
                temp.replace(args.out)
        print(json.dumps(data["widths"][key]), flush=True)


if __name__ == "__main__":
    main()
