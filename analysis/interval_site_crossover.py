"""Certified finite-width site crossover signs."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
sys.path.insert(0, str(ROOT / "run"))

from bond_cylinder import CylinderStrip  # noqa: E402
from interval_open_strip import cell_and_transverse_positions  # noqa: E402
from interval_perron import certify  # noqa: E402
from site_cylinder import SiteCylinderTransfer  # noqa: E402
from site_strip_decay import triangular  # noqa: E402
from strip_decay import honeycomb  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int)
    parser.add_argument("--p", type=Fraction, action="append", required=True)
    parser.add_argument("--max-states", type=int, default=12_000_000)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.width < 1 or any(not 0 < p < 1 for p in args.p):
        parser.error("require a positive width and 0 < p < 1")

    honeycomb_cell, honeycomb_positions = cell_and_transverse_positions("H")
    triangular_cell, triangular_positions = cell_and_transverse_positions("T")
    honeycomb_transfer = SiteCylinderTransfer(
        CylinderStrip(honeycomb_cell, args.width, honeycomb_positions),
        args.max_states, planar_frontier=True)
    triangular_transfer = SiteCylinderTransfer(
        CylinderStrip(triangular_cell, args.width, triangular_positions),
        args.max_states, planar_frontier=True)
    records = {}
    for p in args.p:
        left = certify(honeycomb_transfer, p)
        right = certify(triangular_transfer, 1 - p)
        records[str(p)] = {
            "p": str(p),
            "tau_H": {"lower": left["tau_lower"], "upper": left["tau_upper"]},
            "tau_T": {"lower": right["tau_lower"], "upper": right["tau_upper"]},
            "g_lower": left["tau_lower"] - right["tau_upper"],
            "g_upper": left["tau_upper"] - right["tau_lower"],
            "H": left,
            "T": right,
        }

    ordered = sorted(records.values(), key=lambda record: Fraction(record["p"]))
    lower_candidates = [
        record for record in ordered if record["g_lower"] > 0
    ]
    upper_candidates = [
        record for record in ordered if record["g_upper"] < 0
    ]
    bracket = {}
    if lower_candidates and upper_candidates:
        lower = max(lower_candidates, key=lambda record: Fraction(record["p"]))
        upper = min(upper_candidates, key=lambda record: Fraction(record["p"]))
        if Fraction(lower["p"]) < Fraction(upper["p"]):
            bracket = {
                "p_lower": lower["p"],
                "p_upper": upper["p"],
                "a_lower": 1 / lower["H"]["tau_upper"],
                "a_upper": 1 / upper["H"]["tau_lower"],
            }

    output = {
        "method": "site-finite-width-interval-crossover-v1",
        "width": args.width,
        "records": records,
        "certified_bracket": bracket,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
