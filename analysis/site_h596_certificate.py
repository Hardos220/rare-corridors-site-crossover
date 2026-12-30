"""Assemble or recheck the plane bound using the four independently replayed H596 rows.

Run from the repository root. The original #3205 archive and its #3259
supplement supply all quotient probes and the H584, T396 and T404 checks.
The additional index must extend the old index without changing its entries.
"""
import argparse
import json
import os
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

import site_quotient_window as window
from site_exit_replay import require, write_record
from site_precision_summary import BASE, INDEX, LOWER, REPORTS, ROOT, intersection
from site_replay_audit import check_rmq_primary, check_split_pair, coverage, digest

PARENT = BASE/"branches_0584_0604_h596w9_t404_h15_t11.json"
EXTENDED = BASE/(INDEX.stem+"_H596.json")
PRIMARY = BASE/"rmq/3204/out/H596_s14_resume.json"
PREFIX = BASE/"recovery_20261220/8346/out/H596_s14.json"
ROWS = BASE/"rmq/3110/out/rows_H596_r14.json"
LIFT = BASE/"rmq/3103/out/check_H596_r14_w9.json"
TUBE = ROOT/"8408/out/H596_l14_w9.json"
CHECKS = [path for path in REPORTS if path.parents[1].name != "8526"]+[ROWS, LIFT]
JOBS = [8215, 8231, 8232, 8266, 8267, 8276, 8281, 8301, 8317, 8343,
        8345, 8353, 8380, 8381, 8390, 8403, 8408, 8447]
PROBES = [ROOT/f"8266/out/T11_{p}.json" for p in ("2043_5000", "409_1000", "52_125", "83_200")]
PROBES += [ROOT/f"8276/out/H15_{p}.json" for p in ("1183_2000", "151_250", "2957_5000", "603_1000")]
BRIDGES = [(ROOT/"8215/out/H584_i13c.json", ROOT/"8232/out/H584_l13.json"),
           (PRIMARY, TUBE), (ROOT/"8301/out/T396_s9.json", ROOT/"8231/out/T396_l9.json"),
           (ROOT/"8345/out/T404_s9.json", ROOT/"8343/out/T404_l9.json")]
PRICES = (BASE/"plan_T404r9_4313.json", ROOT/"8381/out/priced_T404r9_4313_pair.json",
          ROOT/"8380/out/priced_T404r9_4313_integer.json")


def check_index(old, new):
    require(new.keys() == old.keys() | {"rmq_rows", "rmq_primaries", "rmq_parent_sha256"}
            and all(new[key] == value for key, value in old.items())
            and new["rmq_parent_sha256"] == window.AUDIT, "changed base audit")
    first, = new["rmq_primaries"]
    rows, = new["rmq_rows"]
    lift, = new["rmq_lifts"]
    require([first["id"], rows["id"], lift["id"]] == [3204, 3110, 3103]
            and [Path(item["path"]) for item in (first, rows, lift)] == [PRIMARY, ROWS, LIFT]
            and Path(first["prefix"]) == PREFIX
            and first["prefix_sha256"] == "e06c6ecec26916a3e2f483291c7089ee2cb991b95987b4db5c3aae3783a6ec49"
            and first["snapshot_sha256"] == "63dd3784ba3b68b74ad3dead9b2e4e7a31e51bdafa2c8c2e385240309f7ccd8e"
            and rows["sha256"] == "a84f3b95586376d861fdb21c775aac6c4f05a1196187c0c2037f41dcf2ed2d16",
            "incorrect H596 job or restart")
    return first, rows, lift


def check_inputs():
    require(__debug__ and digest(INDEX) == window.AUDIT, "wrong index or assertions disabled")
    first, rows, lift = check_index(json.loads(INDEX.read_bytes()), json.loads(EXTENDED.read_bytes()))
    check_rmq_primary(PRIMARY, first)
    require(check_split_pair(PRIMARY, TUBE, rows, lift) == 404, "missing H596 selectors")
    record, = json.loads(PRIMARY.read_bytes())["results"].values()
    require(record["verified"] is False and record["complete"] is True
            and record["p"] == "149/250" and record["q"] == "623/500"
            and record["max_states"] == 330000000, "wrong H596 mask")
    print("Checked H596 restart, four rows, 404 selectors; raw contraction false", flush=True)


def check_coverage(replay):
    expected = {"jobs": JOBS, "quotient_vectors": 8, "tables": 2, "states": 1838608655,
                "branches": 3677217310, "rows": 16, "selectors": 3088, "priced_sweeps": 2,
                "priced_rows": 4, "rmq_primaries": [3204], "rmq_lifts": [3103], "rmq_rows": [3110]}
    require(replay == expected, f"unexpected replay coverage: {replay}")


def check_parent(parent):
    require(parent["verified"] is True and parent["branch_caps"] is True
            and parent["method"] == "site-plane-crossover-cover-v1"
            and parent["a_star"]["upper_sources"]["H"] == PRIMARY.as_posix()
            and parent["a_star"]["upper_sources"]["T"] == BRIDGES[-1][0].as_posix()
            and set(parent["sources"]) == {p.as_posix() for p in PROBES+[a for a, _ in BRIDGES]}
            and all(parent["sources"][a.as_posix()]["proof"]["tubes"] == b.as_posix()
                    for a, b in BRIDGES), "unexpected parent comparison")


def parent_args():
    args = ["--branch-caps", "--tube-shift", "--cover-secants", "--balance-rates",
            "--shift-grid", "1000000"]
    for a, b in BRIDGES:
        args.extend(["--bridge", a, b])
    for path in PROBES:
        args.extend(["--cover", path])
    return args


def run(script, *args, quiet=False):
    result = subprocess.run([sys.executable, "-B", "-u", "analysis/"+script+".py", *args],
                            stdout=subprocess.PIPE if quiet else None, check=False)
    if result.returncode and result.stdout:
        print(result.stdout[-1500:])
    result.check_returncode()


def stage(number, text):
    print(number, text, flush=True)
    if progress := os.getenv("RMQ_PROGRESS_FILE"):
        Path(progress).write_text(f"{number}/4 {text}", encoding="utf-8")
    if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
        raise SystemExit("Stopped between certificate stages")


def check_search(doc, search):
    """Check the requested macroscopic targets against the primitive T grid."""
    h, t = doc["H"], doc["T"]
    require(F(h["exit_occupation"]) == search.occupation
            and F(t["priced_remainder"]["fraction"]) == search.mix
            and F(h["selector_witness"]["tilt"]) >= search.start, "choose a new result path")
    targets = search.via
    stages = t.get("intermediate_witnesses", [])
    require(len(stages) == len(targets) and 1 < min(targets) and max(targets) < search.start
            and targets == sorted(set(targets)), "wrong T targets")
    for step, target in zip(stages, targets, strict=True):
        ratio, tilt = F(step["ratio"]), F(step["tilt"])
        require(ratio > 1 and (ratio*10**7).denominator == 1
                and (tilt-tilt/ratio/10**7)**3 <= target < tilt**3, "different intermediate T tilt")


def verify(upper, *, search=None):
    check_inputs()
    if search and not PARENT.exists():
        run("site_cover_bracket", *parent_args(), "--out", PARENT, quiet=True)
    else:
        run("site_cover_bracket", "--check", PARENT, quiet=True)
    parent = json.loads(PARENT.read_bytes())
    check_parent(parent)
    stage(1, "Checked H584/H596/T396/T404 parent")
    if search and search.proposal:
        from site_profile_cache import proposal
        candidate = search.proposal
        doc = proposal(candidate)
        require(doc["certificate"] == PARENT.as_posix() and doc["certificate_sha256"] == digest(PARENT)
                and doc["p_star"] == parent["p_star"], "proposal has a different parent")
        check_search(doc, search)
        for flags in ([], ["--independent"]):
            run("site_profile_cache", candidate, "--proposal", *flags)
            require(doc == proposal(candidate), "proposal changed during verification")
        if not upper.exists():
            write_record(upper, doc)
        require(doc == json.loads(upper.read_bytes()), "different upper certificate")
    elif search and not upper.exists():
        run("site_rim_certificate", "--source", PARENT, "--rim-pairs", "--inner-five",
            "--reached-t", "--tube-pair", ROOT/"8281/out/T402_l9.json", BRIDGES[-1][1],
            "--mix-t", str(search.mix), *PRICES,
            *[arg for v in search.via for arg in ("--via-t", str(v))],
            "--occupation", str(search.occupation), "--start", str(search.start), "--out", upper)
    else:
        # Keep the bit-vector floods and independent arithmetic in separate
        # interpreters so neither retains the other's cached profiles.
        run("site_profile_cache", upper)
        run("site_outer_crosscheck", upper)
    doc = json.loads(upper.read_bytes())
    require(doc["certificate"] == PARENT.as_posix() and doc["certificate_sha256"] == digest(PARENT)
            and doc["p_star"] == parent["p_star"], "different certificate parent")
    if search:
        check_search(doc, search)
    stage(2, "Checked both exterior comparisons and independent arithmetic")
    replay = coverage(upper, EXTENDED, CHECKS)
    check_coverage(replay)
    stage(3, "Rebuilt replay inputs and matched independent reports")
    lower = window.verify(INDEX)
    require(lower == json.loads(LOWER.read_bytes()), "different lower bound")
    result = dict(method="site-h596-intersection-v1", verified=True, strict=True, mode="site",
                  evidence="plane bounds with independent finite transfer reports",
                  **intersection(doc, lower), replay=replay,
                  sources={p.as_posix(): digest(p) for p in
                           [PARENT, upper, LOWER, INDEX, EXTENDED, PRIMARY, TUBE, PREFIX, *CHECKS]})
    print(result["p_star"], result["a_star"], replay, flush=True)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("upper", type=Path)
    ap.add_argument("--occupation", type=F)
    ap.add_argument("--mix", type=F)
    ap.add_argument("--start", type=F)
    ap.add_argument("--via", type=F, action="append")
    ap.add_argument("--proposal", type=Path, help="rebuild unverified H and T rows without an LP search")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path)
    group.add_argument("--check", type=Path)
    args = ap.parse_args()
    opts = args.occupation, args.mix, args.start, args.via
    if args.check and (args.proposal or any(v is not None for v in opts)):
        ap.error("--check reads the saved witnesses")
    if args.out and not all(opts):
        ap.error("--out needs --occupation, --mix, --start and --via")
    path = args.check or args.out
    require(path != args.upper and PARENT not in (path, args.upper)
            and args.proposal not in (path, args.upper, PARENT), "use separate paths")
    result = verify(args.upper, search=args if args.out else None)
    if args.out and not path.exists():
        write_record(path, result)
    require(result == json.loads(path.read_bytes()), "different summary")
    print(path, digest(path))
    stage(4, "Checked strict plane interval")


if __name__ == "__main__":
    main()
