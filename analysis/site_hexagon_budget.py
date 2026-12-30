"""Exact constants for the finite-size guarantee in Section 6.36.

The large hexagons are never constructed here. This proves a sufficient
size for a different exit test; it does not locate its numerical crossing.
"""
import argparse
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from site_exit_replay import require, write_record
from site_replay_audit import digest

PARENT = "a6d1b7e8493c56f657a1ae7ccfa208b87a0cf88656e401392998d38400df7e32"
RADIUS = 1700
DELTA = F(3, 625)
A_MIN, A_MAX = F(18, 5), F(564, 125)
Q_MIN, Q_MAX = F(107, 100), F(11, 10)
P_STEPS, Q_STEPS = 38, 20


def exp_lower(x):
    require(x > 0, "positive Taylor argument required")
    return sum(x**j/factorial(j) for j in range(25))


def size_check(radius=RADIUS, delta=DELTA):
    """Every comparison below is rational, including the search tolerances."""
    require(type(radius) is int and radius >= 1 and 0 < delta < 1/A_MAX, "bad size parameters")
    n_t = 9*radius**2-3*radius+1
    n_h = 6*radius**2+2
    # At q in [1.07, 1.10], lambda = 3 log(q) lies between 1/5 and 3/10.
    # At the high end lambda > 1/A_MIN.
    require(3*((Q_MIN-1)-(Q_MIN-1)**2/2) > F(1, 5)
            and 3*((Q_MAX-1)-(Q_MAX-1)**2/2) > 1/A_MIN, "tilt interval")
    require(F("0.398")**3 > F(1, 4)**2 and F(3, 4)**3 > F("0.602")**2
            and F(2, 3)/A_MIN < F(1, 5), "occupation range")
    for margin in (F(3, 2)/A_MAX-3*(Q_MAX-1), 1/A_MAX-3*(Q_MIN-1)):
        require(12*radius < F(99, 100)*exp_lower(margin*radius), "endpoint signs")

    # Each of the two T shells contributes at most R+1 on its top
    # and at most two sites at each intermediate primitive height.
    require(exp_lower(F(2*radius, 5)) > 2*(radius+1), "bottom edge")
    envelope = 2*(radius+1)+1+4*15
    require(envelope < F(99, 100)*exp_lower(delta*radius), "insufficient radius")

    # Compare two positive monomials before summing; e^x <= 1/(1-x).
    error_p = F(2*max(n_t, n_h), 2**P_STEPS)
    error_q = (3*radius+1)*(Q_MAX-Q_MIN)/2**Q_STEPS
    require(error_p+error_q < F(1, 1000)
            and F(99, 100) < F(199, 200)*F(999, 1000) < F(199, 200)/F(999, 1000) < 1,
            "insufficient bisection precision")
    rate_floor = 1/A_MAX-delta
    width = delta*A_MAX/rate_floor
    half_p = delta/(F(27, 5)*rate_floor)
    require(exp_lower(F(1)) > F(27, 10) and width < F(1, 10) and half_p < F(41, 10000),
            "target precision")
    return {"radius": radius, "T_sites": n_t, "H_sites_per_orbit_at_most": n_h,
            "boundary_envelope": envelope, "rate_gap_lt": str(delta), "a_width_lt": str(width),
            "p_half_width_lt": str(half_p), "tilt_T": [str(Q_MIN), str(Q_MAX)],
            "tilt_H": "tilt_T^3", "occupation_H": ["1/4", "3/4"], "occupation_T": "1-occupation_H",
            "p_bisections": P_STEPS, "tilt_bisections": Q_STEPS, "log_error_lt": "1/1000",
            "row_min": "99/100", "row_max_exclusive": "1"}


def verify(parent):
    require(digest(parent) == PARENT, "wrong isolated parent")
    src = json.loads(parent.read_bytes())
    require(src["verified"] is True and F(src["a_star"]["lower"]) >= A_MIN
            and F(src["a_star"]["upper"]) <= A_MAX and F(src["p_star"]["lower"]) > F("0.398")
            and F(src["p_star"]["upper"]) < F("0.602"), "insufficient parent bounds")
    return {"method": "site-hexagon-size-v1", "verified": True, "mode": "site",
            "scope": "sufficient finite size and search precision conditional on the parent interval",
            "numerical_bracket": False, "hexagons_evaluated": 0,
            "parent": parent.as_posix(), "parent_sha256": PARENT, **size_check()}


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
    require(result == json.loads(path.read_bytes()), "wrong saved size check")
    print("Sufficient R:", RADIUS, "No large hexagon was evaluated.")
    print("SHA256", digest(path))


if __name__ == "__main__":
    main()
