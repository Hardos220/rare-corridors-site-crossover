"""Rational error budget for the transverse quotient at the plane crossing.

The estimate uses the two arms at a repeated projection (Section 6.37).
It needs no large transfer table and produces no numerical cylinder root.
"""
import argparse
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from site_exit_replay import require, write_record
from site_hexagon_budget import A_MAX, PARENT
from site_replay_audit import digest

GAP = F(1, 200)
WIDTHS = {"H": 101, "T": 102}
FLOORS = {"H": F(117, 200), "T": F(199, 500)}


def arm_sum(w, r, a):
    """Sum over both winding signs, all nonzero windings and all endpoint cells."""
    b = 1+2*a
    plateau = (r*w+1)*(F(w, 2)+b)
    above = r*a*(b+a)
    below = r*a/2*(w+b+a/2)
    # Outward rounding of exp(-w/a) on a 10^-18 grid keeps the output small.
    series = sum((w/a)**j/factorial(j) for j in range(71))
    z = F(-(-10**18//series), 10**18)
    require(0 < z < 1, "exponential enclosure")
    return 2*z*(1+z)/(1-z)**3*(plateau+above+below)


def collision_bound(family, w, gap=GAP, a=A_MAX):
    """Upper bound at lambda=tau if tau_W >= tau+gap and tau >= 1/a."""
    require(family in FLOORS and type(w) is int and w >= 2 and isinstance(gap, F)
            and gap > 0 and isinstance(a, F) and a > 0, "bad collision parameters")
    p = FLOORS[family]
    r = 3 if family == "T" else 1
    factor = 1/p if family == "T" else (1+p)*(1+1/p**2)/p**2
    trunk = w*(1+r/gap+r*a/2)
    return factor*trunk*arm_sum(w, r, a)


def check_size(widths, gap=GAP):
    require(widths.keys() == FLOORS.keys(), "both families required")
    bounds = {f: collision_bound(f, w, gap) for f, w in widths.items()}
    require(all(0 < u < 1 for u in bounds.values()), "collision bound fails")
    width = A_MAX**2*gap/(1+A_MAX*gap)
    radius = A_MAX*gap/F(27, 5)
    require(width+F(1, 2500) < F(1, 10) and sum(F(1, factorial(k)) for k in range(6)) > F(27, 10),
            "insufficient rounding margin")
    return {"widths": widths, "occupation_floors": {k: str(v) for k, v in FLOORS.items()},
            "collision_upper": {k: str(v) for k, v in bounds.items()}, "rate_gap_lt": str(gap),
            "a_star_minus_a_cylinder_lt": str(width), "p_location_error_lt": str(radius),
            "allowed_cylinder_interval_width": "1/2500"}


def verify(parent):
    require(digest(parent) == PARENT, "wrong isolated parent")
    src = json.loads(parent.read_bytes())
    require(src["verified"] is True and F(src["a_star"]["upper"]) <= A_MAX
            and F(src["p_star"]["lower"]) >= FLOORS["H"]
            and 1-F(src["p_star"]["upper"]) >= FLOORS["T"], "parent out of range")
    return {"method": "site-quotient-collision-size-v1", "verified": True, "mode": "site",
            "scope": "sufficient widths conditional on the isolated parent and the two-arm estimate",
            "numerical_bracket": False, "operators_evaluated": 0,
            "parent": parent.as_posix(), "parent_sha256": PARENT, **check_size(WIDTHS)}


def main():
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
    require(result == json.loads(path.read_bytes()), "wrong saved collision bounds")
    print("Sufficient widths:", WIDTHS, "No large transfer was evaluated.")
    print("SHA256", digest(path))


if __name__ == "__main__":
    main()
