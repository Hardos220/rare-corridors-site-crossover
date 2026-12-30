"""Certified Perron intervals for planar open transverse strips."""

import argparse
from fractions import Fraction
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "run"))

from bond_cylinder import CylinderTransfer  # noqa: E402
from interval_perron import certify  # noqa: E402
from open_strip import OpenStrip  # noqa: E402
from site_cylinder import SiteCylinderTransfer  # noqa: E402
from site_strip_decay import triangular  # noqa: E402
from strip_decay import A, B, E1, E2, honeycomb, triangular_dual  # noqa: E402
import numpy as np  # noqa: E402


def cell_and_transverse_positions(family):
    if family == "H":
        cell = honeycomb()
        points = np.vstack((E1, E2))
    else:
        cell = triangular()
        points = np.vstack(([0.0, 0.0], E1, E2))
    basis = np.column_stack((A, B))
    fractions = np.round(np.linalg.solve(basis, points.T).T, 9)
    offsets = np.floor(fractions).astype(np.int64)
    fractions -= offsets
    order = sorted(range(len(points)),
                   key=lambda index: (fractions[index, 1],
                                      fractions[index, 0]))
    return cell, [float(fractions[index, 0]) for index in order]


def normal_cell(family):
    """Reindex the plane so that the infinite strip follows D=2B-A.

    Return the cell and the *macroscopic* longitudinal advance per period.
    Orbit order is specified explicitly because it defines the sweep.
    """
    if family == "T":
        # Primitive (x,y) -> (d=2x+y, a=-x), y=d+2a.  The three
        # unoriented edges become (1,0), (0,1), (-1,1). At fixed d
        # the increment of a advances two primitive y steps.
        return (1, [(0, 0, 1, 0), (0, 0, 0, 1), (0, 0, -1, 1)]), Fraction(2, 3)
    if family != "H":
        raise ValueError("unknown site family")
    # (2s+o,d,n) -> (o,d+offset[2s+o]-n,2n+s) in the original cell.
    # The offsets align both layers at the same transverse boundary.
    _, edges = honeycomb()
    offset = (0, 0, 0, -1)
    period = []
    for s in range(2):
        for u, v, dx, dy in edges:
            jump, next_s = divmod(s+dy, 2)
            left, right = 2*s+u, 2*next_s+v
            period.append((left, right, dx+offset[left]-offset[right]+jump, jump))
    return (4, period), Fraction(2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("bond", "site"))
    parser.add_argument("family", choices=("H", "T"))
    parser.add_argument("width", type=int)
    parser.add_argument("p", type=Fraction)
    parser.add_argument("--max-states", type=int, default=12_000_000)
    parser.add_argument("--no-pruning", action="store_true",
                        help="retain all reachable site frontier partitions")
    parser.add_argument("--normal", action="store_true",
                        help="site strip along 2B-A; requires --no-pruning")
    parser.add_argument(
        "--packed", action="store_true",
        help="compile site states as compact integer keys")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.width < 1 or not 0 < args.p < 1:
        parser.error("width must be positive and 0 < p < 1")

    if args.normal:
        if args.mode != "site" or not args.no_pruning:
            parser.error("--normal requires site --no-pruning")
        cell, advance = normal_cell(args.family)
        strip = OpenStrip(cell, args.width)
    else:
        cell, transverse_positions = cell_and_transverse_positions(args.family)
        strip = OpenStrip(cell, args.width, transverse_positions)
    progress_path = os.environ.get("RMQ_PROGRESS_FILE")

    def progress(message):
        if progress_path:
            Path(progress_path).write_text(message, encoding="utf-8")

    checkpoint_path = (
        args.out.with_name(args.out.name + ".compile.pkl")
        if args.packed and args.mode == "site" else None)
    if args.mode == "site":
        transfer = SiteCylinderTransfer(
            strip, args.max_states, planar_frontier=not args.no_pruning,
            packed=args.packed, checkpoint_path=checkpoint_path,
            progress=progress)
    else:
        cell = triangular_dual() if args.family == "T" else honeycomb()
        strip = OpenStrip(cell, args.width)
        transfer = CylinderTransfer(
            strip, args.max_states,
            streaming=True)

    record = certify(transfer, args.p)
    record.update(
        mode=args.mode,
        family=args.family,
        width=args.width,
        p=str(args.p),
        topology="open-planar-strip",
        longitudinal_coordinate="macroscopic-B",
        frontier_pruning=(
            "noncrossing-planar" if args.mode == "site" and not args.no_pruning else "none"),
    )
    if args.mode == "site":
        record["state_encoding"] = "packed-int5" if args.packed else "tuple"
    if args.normal:
        record.update(longitudinal_coordinate="normal-period-v1",
                      macroscopic_B_per_period=str(advance),
                      tau_units="per transfer period")
    progress("completed interval certificate")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.out.with_name(args.out.name + ".tmp")
    tmp.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    tmp.replace(args.out)
    print(json.dumps({k: v for k, v in record.items() if k != "vector_hex"}, indent=2))


if __name__ == "__main__":
    main()
