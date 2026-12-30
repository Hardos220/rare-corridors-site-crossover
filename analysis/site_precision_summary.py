"""Intersect the independently replayed site bounds and check the size estimates.

Run at the root of the project or of the extracted #3205 archive with the
precision supplement. The large transfer computations are authenticated by
their saved integer reports. The new endpoint arithmetic is rerun here.
"""
import argparse
import json
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

import site_hexagon_budget
import site_quotient_gap
import site_quotient_window
from site_exit_replay import require, write_record
from site_replay_audit import coverage, digest

ROOT = Path("results/followup_a100")
BASE = ROOT/"bk_v2/cover"
PARENT = BASE/"mix50_h599w9_t402_t404_h15_t11_59510_59515.json"
UPPER = BASE/"via80_h599w9_t402_t404_h15_t11_59500_fine.json"
INDEX = BASE/"jobs_20261220_through_8526_75_rmq3103.json"
LOWER = BASE/"quotient_window_h15_t11.json"
HEXAGON = BASE/"hexagon_size_r1700.json"
QUOTIENT = BASE/"quotient_gap_h101_t102.json"
REPORTS = [ROOT/path for path in (
    "8267/out/check_H584_r13.json", "8317/out/replay_graph_T11.json", "8403/out/check_T402_T404.json",
    "8390/out/check_T396_r9.json", "8526/out/check_H599_r13_w9.json", "8353/out/replay_graph_H15.json",
    "8447/out/check_T404_r9.json")]


def read_verified(path, expected):
    require(digest(path) == expected, f"wrong digest: {path}")
    data = json.loads(path.read_bytes())
    require(data["verified"] is True, f"failed verification: {path}")
    return data


def intersection(document, lower):
    require(document["method"] == "site-outer-hexagon-v1" and document["verified"] is True
            and lower["method"] == "site-quotient-window-v1" and lower["verified"] is True
            and lower["plane_upper_bound"] is False, "wrong comparison types")
    a = document["a_star"]
    left, right = lower["plane_a_star_gt"], a["upper"]
    require(0 < F(a["lower"]) < F(left) < F(right), "invalid endpoints")
    width = format(Decimal(right)-Decimal(left), "f")
    require(F(width) == F(right)-F(left), "inexact subtraction")
    return {"p_star": document["p_star"], "a_star": {"lower": left, "upper": right,
            "upper_exact": a["upper_exact"], "width": width}}


def verify():
    require(__debug__, "run with assertions enabled")
    upper = read_verified(UPPER, "316cc9730df22621510cd25f6110785019674d5463b5ad2a9c7a9e09366d2317")
    lower = read_verified(LOWER, "6bd22a536ea19c613dc64d3e4548cb8103d73c7b549640be955b0fe2aea6708e")
    parent = read_verified(PARENT, site_hexagon_budget.PARENT)
    require(upper["certificate_sha256"] == parent["certificate_sha256"]
            and upper["certificate"] == parent["certificate"], "different parent")
    require(lower == site_quotient_window.verify(INDEX), "quotient window mismatch")
    for path, module in ((HEXAGON, site_hexagon_budget), (QUOTIENT, site_quotient_gap)):
        report = module.verify(PARENT)
        require(report["numerical_bracket"] is False and json.loads(path.read_bytes()) == report,
                "wrong size check")
    print("Quotient window and two finite-size budgets checked", flush=True)
    from site_outer_crosscheck import verify as check_outer
    check_outer(upper)
    print("Checked the independent arithmetic, including both plane signs", flush=True)
    replay = coverage(UPPER, INDEX, REPORTS)
    require({8266, 8276, 8317, 8353} <= set(replay["jobs"]) and len(replay["jobs"]) == 20
            and (replay["quotient_vectors"], replay["tables"], replay["states"], replay["branches"])
            == (8, 2, 1838608655, 3677217310)
            and (replay["rows"], replay["selectors"], replay["priced_sweeps"], replay["priced_rows"])
            == (16, 3056, 2, 4), "incomplete coverage")
    return {"method": "site-precision-intersection-v1", "mode": "site", "verified": True,
            "evidence": "plane inequalities using recorded independent transfers",
            "strict": True, **intersection(upper, lower), "replay": replay,
            "sources": {p.as_posix(): digest(p) for p in (UPPER, LOWER, INDEX, PARENT, *REPORTS)},
            "size_checks_only": {p.as_posix(): digest(p) for p in (HEXAGON, QUOTIENT)}}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    dest = ap.add_mutually_exclusive_group(required=True)
    dest.add_argument("--check", type=Path)
    dest.add_argument("--out", type=Path)
    args = ap.parse_args()
    record = verify()
    path = args.out or args.check
    if args.out and not path.exists():
        write_record(path, record)
    require(record == json.loads(path.read_bytes()), "different precision summary")
    print(record["p_star"], record["a_star"], record["replay"])
    print("SHA256", digest(path))


if __name__ == "__main__":
    main()
