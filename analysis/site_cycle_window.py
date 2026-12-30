"""Check only the truncation errors in the site-cylinder exit test.

The interior expectations have not been evaluated. No new plane bound.
Run from the repository root with the inputs of the H596 archive.
"""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from site_exit_replay import require, write_record
from site_quotient_unordered import PARENT
from site_quotient_window import header
from site_replay_audit import check_cover_item, digest

ROOT = Path("results/followup_a100")
BASE = ROOT/"bk_v2/cover"
SUMMARY = BASE/"precision_h596w9_t402_t404_h15_t11_59595.json"
WINDOW = BASE/"quotient_window_h15_t11.json"
REPLAY = ROOT/"8353/out/replay_graph_H15.json"
PROBE = ROOT/"8276/out/H15_603_1000.json"
P = F(5923, 10000)
INTERIOR = F(99, 100)


def ceiling(value):
    return F(-(-value*10**12//1), 10**12)


def errors(width, orbits, s, b, z, j, limit):
    """A common upper bound for the two H orbits, or the only T orbit."""
    require(width >= 2 and orbits in (1, 2) and 0 < s < 1 and 0 < b*z < 1
            and z > 1 and 0 <= j < limit, "invalid truncation")
    c = width*(1+(orbits-1)/s)
    positive = (b*z)**(j+1)
    outside = c*(positive/(1-b*z)+(b/z)**(j+1)/(1-b/z))
    # Sum z^k over -j..j by extending the lower endpoint to -infinity.
    # Combine z^(j+1) with b^(limit+1) before taking powers.
    boundary = width*orbits*2*s*c*positive*b**(limit-j)/((z-1)*(1-b))
    return ceiling(outside), ceiling(boundary)


def h_chord(p, first, second, b):
    """Hölder on each extreme site count, raised to an integer power."""
    v, w = F(1183, 2000), F(603, 1000)
    require(v < p < w and 0 < first < second < 1 and 0 < b < 1, "wrong chord")
    theta = (p-v)/(w-v)
    k, n = theta.as_integer_ratio()
    for u, a, d in ((p, v, w), (1-p, 1-v, 1-w)):
        require(first**(n-k)*second**k*(u**n/(a**(n-k)*d**k))**30 < b**n,
                "H chord does not give this multiplier")
    return theta


def inputs():
    require(digest(SUMMARY) == PARENT, "wrong H596 summary")
    summary = json.loads(SUMMARY.read_bytes())
    require(summary["strict"] is True and summary["verified"] is True, "unverified parent")
    hashes = {p.as_posix(): summary["sources"][p.as_posix()] for p in (WINDOW, REPLAY)}
    require(all(digest(Path(k)) == v for k, v in hashes.items()), "changed spectral inputs")
    window, replay = [json.loads(path.read_bytes()) for path in (WINDOW, REPLAY)]
    require(window["verified"] is True and window["quotients"] == {"H": 15, "T": 11}
            and window["plane_a_star_gt"] == summary["a_star"]["lower"]
            and replay["complete"] is True, "wrong quotients")
    ref, item = next((src, row) for src, row in zip(replay["inputs"], replay["checks"], strict=True)
                     if src["source"] == PROBE.name)
    require(digest(PROBE) == ref["sha256"] == item["sha256"], "wrong H603 probe")
    record = header(PROBE)
    require(record["family"] == "H" and record["width"] == 15 and record["p"] == "603/1000"
            and record["period_sites"] == 30 and record["topology"] == "quotient-by-WA",
            "wrong H603 geometry")
    check_cover_item(item, PROBE, record)
    hashes.update({SUMMARY.as_posix(): PARENT, PROBE.as_posix(): ref["sha256"]})
    spectral = window["spectral_per_B"]
    return (hashes, F(window["plane_a_star_gt"]), F(spectral["1183/2000"][1]),
            F(float.fromhex(record["rho_upper_hex"])), F(spectral["2043/5000"][1]))


def verify():
    hashes, lower, first, second, t_upper = inputs()
    h, t = F(1529, 2000), F(913, 1000)
    theta = h_chord(P, first, second, h)
    require(0 < 1-P < F(2043, 5000) and 0 < t_upper < t**3, "T monotonicity or unit error")
    rows = {}
    for family, width, orbits, s, b, z, r, j, limit in (
            ("H", 15, 2, P, h, F(8151, 6250), 1, 5000, 5020),
            ("T", 11, 1, 1-P, t, F(13657, 12500), 3, 5500, 5600)):
        x = (z-1)/(z+1)
        rate_floor = 2*r*sum(x**k/k for k in range(1, 14, 2))
        require(x > 0 and rate_floor*(lower+F(1, 10)) > 1, "tilt too small")
        tail, boundary = errors(width, orbits, s, b, z, j, limit)
        require(tail+boundary+INTERIOR < 1, "insufficient budget")
        rows[family] = {"width": width, "occupation": str(s), "primitive_rows_per_B": r,
                        "b": str(b), "z": str(z), "rate_floor": str(rate_floor),
                        "J": j, "L": limit, "sites": width*orbits*(2*limit+1),
                        "outside_upper": str(tail), "boundary_upper": str(boundary)}
    return {"method": "site-cycle-window-budget-v1", "mode": "site", "verified": True,
            "scope": "arithmetic of the two tails only; interior contraction untested",
            "interior_expectations_evaluated": 0, "numerical_bracket": False,
            "sources": hashes, "H_chord": str(theta), "target_width": "1/10",
            "required_interior_at_most": str(INTERIOR), "branches": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    data = verify()
    path = args.out or args.check
    if args.out and not path.exists():
        write_record(path, data)
    require(json.loads(path.read_bytes()) == data, "different window check")
    for f, row in data["branches"].items():
        print(f, row["sites"], row["outside_upper"], row["boundary_upper"])
    print("Tails only. Interior untested. SHA256", digest(path))
