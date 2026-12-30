"""Estimate the site-percolation logarithmic crossover on pure cylinders."""

import argparse
import json
import math
import sys
from functools import cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "run"))
sys.path.insert(0, str(ROOT / "analysis"))
from periodic_checks import Cell
from site_cylinder import SiteCylinderTransfer
from strip_decay import A, B, E1, E2, honeycomb
from make_followup import domain_cell
from bond_cylinder import CylinderStrip, ordered_cell


def triangular():
    _, edges = domain_cell(1, "triangular")
    data = dict(
        nv=3,
        T1=A,
        T2=B,
        pos=np.vstack(([0.0, 0.0], E1, E2)),
        edges=edges,
        vertex_configs=[[3] * 6 for _ in range(3)],
    )
    cell = Cell(data)
    if cell.validity() != "ok":
        raise ValueError(f"invalid periodic triangular embedding: {cell.validity()}")
    return ordered_cell(cell.M, cell.P, cell.edges)


def estimate(tri, hexagonal, width, max_states):
    direct = SiteCylinderTransfer(CylinderStrip(hexagonal, width), max_states)
    other = SiteCylinderTransfer(CylinderStrip(tri, width), max_states)

    @cache
    def rates(p):
        return -math.log(direct.rate(p)), -math.log(other.rate(1 - p))

    def difference(p):
        left, right = rates(p)
        return left - right

    p = float(brentq(difference, 0.5, 0.6975, xtol=2e-12))
    tau_h, tau_t = rates(p)
    return dict(width=width, p=p, tau_h=tau_h, tau_triangular=tau_t,
                a=1 / tau_h, residual=abs(tau_h - tau_t),
                states=[direct.total_states, other.total_states])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", type=int, nargs="+")
    parser.add_argument("--max-states", type=int, default=12_000_000)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if min(args.widths) < 1:
        parser.error("widths must be positive")
    data = dict(method="site-periodic-strip-B", widths={})
    if args.out and args.out.exists():
        data = json.loads(args.out.read_text(encoding="utf-8"))
        if data.get("method") != "site-periodic-strip-B":
            parser.error("existing JSON was created with another method")

    tri, hexagonal = triangular(), honeycomb()
    for width in sorted(set(args.widths)):
        key = str(width)
        if key not in data["widths"]:
            data["widths"][key] = estimate(tri, hexagonal, width, args.max_states)
            if args.out:
                args.out.parent.mkdir(parents=True, exist_ok=True)
                tmp = args.out.with_suffix(args.out.suffix + ".tmp")
                tmp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
                tmp.replace(args.out)
        print(json.dumps(data["widths"][key]), flush=True)


if __name__ == "__main__":
    main()
