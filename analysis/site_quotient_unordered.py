"""Sufficient cylinder widths from unordered pairs of lifts (Section 6.38).

The input is the checked H596 plane summary. No transfer matrix is built.
"""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from site_exit_replay import require, write_record
from site_quotient_gap import FLOORS, collision_bound
from site_replay_audit import digest

PARENT = "4cfa1a33e2160ff93e38e7b83a342ee1b3a9ae85ea8e1dbd5242f7152469c6e8"
A = F(10811, 2500)
TILT = F(393803, 312500)
GAP = F(17, 3125)
WIDTHS = {"H": 92, "T": 93}


def unordered(family, width):
    """Sum the three powers of the positive winding number separately."""
    require(family in FLOORS and type(width) is int and width >= 2, "invalid cylinder")
    p = FLOORS[family]
    r = 1 if family == "H" else 3
    # Sum over fork and exit orbits, keeping the root orbit fixed.
    orbits = range(2 if family == "H" else 1)
    coefficient = sum(p ** (-1-int(j != 0)-2*int(j != k)) for j in orbits for k in orbits)
    b = 1+2*A
    z = 1/TILT**width
    m0 = z/(1-z)
    m1 = m0/(1-z)
    m2 = m1*(1+z)/(1-z)
    plateau = F(r, 2)*width**2*m2+(r*b+F(1, 2))*width*m1+b*m0
    above = r*A*(b+A)*m0
    below = r*A/2*(width*m1+(b+A/2)*m0)
    return coefficient*width*(1+r/GAP+r*A/2)*(plateau+above+below)


def check_size(widths):
    require(widths.keys() == FLOORS.keys(), "need both quotients")
    bounds = {f: unordered(f, w) for f, w in widths.items()}
    # Recheck with the old Taylor majorant, deleting the winding sign factor.
    taylor = {f: collision_bound(f, w, GAP, A)/2 for f, w in widths.items()}
    require(all(0 < bounds[f] < taylor[f] < 1 for f in widths), "failed collision test")
    error = A**2*GAP/(1+A*GAP)
    rounding = F(1, 2500)
    require(error+rounding < F(1, 10), "insufficient rounding margin")
    return {"widths": widths, "a_ceiling": str(A), "tilt_floor": str(TILT),
            "occupation_floors": {f: str(p) for f, p in FLOORS.items()},
            "collision_upper": {f: str(b) for f, b in bounds.items()},
            "taylor_upper": {f: str(b) for f, b in taylor.items()},
            "rate_gap_lt": str(GAP), "a_star_minus_a_cylinder_lt": str(error),
            "p_location_error_lt": str(A*GAP/F(27, 5)),
            "allowed_cylinder_interval_width": str(rounding)}


def verify(parent):
    require(digest(parent) == PARENT, "wrong H596 summary")
    data = json.loads(parent.read_bytes())
    require(data["method"] == "site-h596-intersection-v1" and data["mode"] == "site"
            and data["verified"] is True and data["strict"] is True
            and F(data["a_star"]["upper"]) < A
            and data["a_star"]["upper_exact"] == f"1/log({TILT})"
            and F(data["p_star"]["lower"]) > FLOORS["H"]
            and 1-F(data["p_star"]["upper"]) > FLOORS["T"], "bad plane bounds")
    return {"method": "site-unordered-quotient-size-v1", "mode": "site", "verified": True,
            "scope": "sufficient widths under the H596 bound and the unordered two-arm estimate",
            "numerical_bracket": False, "operators_evaluated": 0,
            "parent": parent.as_posix(), "parent_sha256": PARENT, **check_size(WIDTHS)}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("parent", type=Path)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path)
    group.add_argument("--check", type=Path)
    args = ap.parse_args()
    result = verify(args.parent)
    path = args.out or args.check
    if args.out and not path.exists():
        write_record(path, result)
    require(result == json.loads(path.read_bytes()), "wrong saved size certificate")
    for family, width in WIDTHS.items():
        print(family, width, float(F(result["collision_upper"][family])),
              float(F(result["taylor_upper"][family])))
    print("No large transfer evaluated. SHA256", digest(path))
