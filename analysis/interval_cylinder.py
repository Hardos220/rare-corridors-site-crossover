"""Certified Perron intervals for a finite-width percolation cylinder."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "run"))

from bond_cylinder import CylinderStrip, CylinderTransfer  # noqa: E402
from interval_open_strip import cell_and_transverse_positions  # noqa: E402
from interval_perron import certify  # noqa: E402
from site_cylinder import SiteCylinderTransfer  # noqa: E402
from site_strip_decay import triangular  # noqa: E402
from strip_decay import honeycomb, triangular_dual  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("bond", "site"))
    parser.add_argument("family", choices=("H", "T"))
    parser.add_argument("width", type=int)
    parser.add_argument("p", type=Fraction)
    parser.add_argument("--max-states", type=int, default=12_000_000)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.width < 1 or not 0 < args.p < 1:
        parser.error("width must be positive and 0 < p < 1")

    if args.mode == "site":
        cell, positions = cell_and_transverse_positions(args.family)
        transfer = SiteCylinderTransfer(
            CylinderStrip(cell, args.width, positions), args.max_states,
            planar_frontier=True)
    else:
        cell = honeycomb() if args.family == "H" else triangular_dual()
        transfer = CylinderTransfer(CylinderStrip(cell, args.width),
                                    args.max_states, streaming=True)

    record = certify(transfer, args.p)
    record.update(mode=args.mode, family=args.family, width=args.width,
                  p=str(args.p))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(record, indent=2) + "\n",
                            encoding="utf-8")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
