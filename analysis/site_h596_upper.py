"""Verify the H596/T404 upper bound without loading any cylinder vectors.

The proof here uses only the finite exits. The signs and the lower bound
in the intersection are taken from the separately checked #3259 archive.
Use site_h596_certificate.py to replay all components together.
"""
import argparse
import json
import os
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import site_h596_certificate as cert
import site_replay_audit as audit
from site_exit_replay import require, write_record
from site_profile_cache import proposal

PREVIOUS = cert.BASE/"precision_h599w9_t402_t404_h15_t11.json"
PRIOR_HASH = "4b1cc599093cdcf2566a6aa6575e35029447095c9a62e5bcf2a58f6565610e46"
T_EXIT, T_TUBE = cert.BRIDGES[-1]
T_LOW = cert.ROOT/"8281/out/T402_l9.json"
PAIR = cert.ROOT/"8403/out/check_T402_T404.json"
ROWS = cert.ROOT/"8447/out/check_T404_r9.json"
GPUQ = [T_LOW, T_TUBE, T_EXIT, *cert.PRICES[1:], PAIR, cert.TUBE, ROWS]
INPUTS = [PREVIOUS, cert.LOWER, cert.INDEX, cert.EXTENDED, cert.PARENT, cert.PREFIX,
          cert.PRICES[0], *GPUQ, *(p.parents[1]/"exit.json" for p in GPUQ)]
for output in (cert.PRIMARY, cert.ROWS, cert.LIFT):
    INPUTS.extend([output, output.parents[1]/"log.txt", output.parents[1]/"status.json"])


def read(path):
    return json.loads(path.read_bytes())


def bind(doc):
    """The four exterior tests are only reusable with the exact named sweeps."""
    previous = read(PREVIOUS)
    lower = read(cert.LOWER)
    require(audit.digest(PREVIOUS) == PRIOR_HASH and previous["strict"] is previous["verified"] is True
            and audit.digest(cert.LOWER) == previous["sources"][cert.LOWER.as_posix()]
            and lower["plane_a_star_gt"] == previous["a_star"]["lower"]
            and doc["p_star"] == previous["p_star"], "wrong inherited bounds")
    require(doc["certificate"] == cert.PARENT.as_posix()
            and doc["certificate_sha256"] == audit.digest(cert.PARENT), "different parent")
    parent = read(cert.PARENT)
    cert.check_parent(parent)
    for family, path, tube in (("H", cert.PRIMARY, cert.TUBE), ("T", T_EXIT, T_TUBE)):
        source = parent["sources"][path.as_posix()]
        require(source["family"] == family and source["kind"] == "reweighted"
                and source["sha256"] == audit.digest(path)
                and source["proof"]["overlap_rule"] == "contact-branch-caps-v1"
                and source["proof"]["tubes_sha256"] == audit.digest(tube), "wrong anchor source")
    t = doc["T"]
    require(t["extension_rule"] == "increasing-tube-tails-v1"
            and t["selector_witness"]["ring_rule"] == "triangular-reached-parents-v4"
            and not {"mask_inputs", "mask_rule", "lift_h"}.intersection(doc["H"])
            and not {"mask_inputs", "mask_rule"}.intersection(t), "unsupported additional source")
    for refs, paths in ((t["tube_pair"], (T_LOW, T_TUBE)), (t["priced_remainder"]["sources"], cert.PRICES)):
        require(refs == [{"path": p.as_posix(), "sha256": audit.digest(p)} for p in paths],
                "wrong T sources")
    return parent, lower


def replay(doc):
    """Regenerate the integer protocols for the upper bound, including both T tubes."""
    import site_exit_replay
    import site_tube_replay

    cert.check_inputs()
    jobs = read(cert.EXTENDED)["jobs"]

    def evidence(path, expected=None):
        job, = [j for j in jobs if j["id"] == int(path.parents[1].name)]
        item, = [e for e in job["files"] if e["path"] == path.as_posix()]
        key = audit.digest(path)
        require(job["state"] == "COMPLETED" and job["exit_code"] == 0
                and read(path.parents[1]/"exit.json")["exit_code"] == 0
                and key == item["sha256"] and expected in (None, key), "invalid upper-bound job")
        return key, job["id"], item

    ids = sorted(evidence(path)[1] for path in GPUQ)
    require(len(set(ids)) == len(GPUQ), "repeated GPUQ job")
    require(audit.remainder_sources(doc["T"]["priced_remainder"], evidence) == 2,
            "missing T price comparison")
    rows = site_exit_replay.replay(T_EXIT, T_TUBE, None, ROWS, read(ROWS)["max_states"], check=True)
    pair = site_tube_replay.replay([T_LOW, T_TUBE], PAIR, read(PAIR)["max_states"])
    require(len(rows["checks"]) == 572 and len(pair["checks"]) == 2272, "missing T records")
    return {"gpuq": ids, "rmq": [3103, 3110, 3204], "H_rows": 4, "H_selectors": 404,
            "T_rows": 4, "T_selectors": 568, "T_tube_inequalities": 2272, "T_priced_sweeps": 2}


def check_rate(doc, h, t):
    require(0 < F(doc["H"]["exit_occupation"]) < 1
            and F(doc["H"]["exit_occupation"])+F(doc["T"]["exit_occupation"]) == 1,
            "occupations must be complementary")
    require(1 < h < t**3 and doc["a_star"]["upper_exact"] == f"1/log({h})", "wrong rate units")
    with localcontext() as ctx:
        ctx.prec = 75
        upper = 1/(Decimal(h.numerator)/Decimal(h.denominator)).ln()
        require(0 < Decimal(doc["a_star"]["upper"])-upper <= Decimal("1e-12"), "wrong rounding")
    print("Independent upper bound:", upper, flush=True)


def independent(doc, parent):
    """Check both base contractions and both improvements, independently of the LP."""
    import site_certificate_crosscheck as base
    import site_outer_crosscheck as exterior
    import site_triangle_check as tri

    rates = {}
    for family, scale in (("H", 1), ("T", 3)):
        name = parent["a_star"]["upper_sources"][family]
        source = parent["sources"][name]
        proof = source["proof"]
        raw = base.read(name, source["sha256"])
        rec, = raw["results"].values()
        require(raw["method"] == "site-finite-box-v2" and raw["family"] == family
                and rec["complete"] is True and rec["scale"] == base.S
                and rec["rate_scale"] == scale and rec["frontier_pruning"] == "none"
                and rec["p"] == source["occupation"], "wrong base sweep")
        values = [F(row["weight_upper_num"], base.S) for row in rec["rows"]]
        require((max(values) < 1) is rec["verified"], "wrong raw flag")
        q = base.row_proof(family, rec, source, values)
        require(q == F(proof["tilt"]) and q**scale == F(source["exp_rate"]), "wrong base factor")
        tubes = base.read(proof["tubes"], proof["tubes_sha256"])
        if family == "H":
            rates[family] = exterior.h_rows(rec, tubes, doc["H"], q)
        else:
            rates[family] = tri.verify(rec, tubes, doc["T"], proof, exterior.mask_data)
    check_rate(doc, rates["H"], rates["T"])


def verify(draft, work=None):
    require(__debug__ and draft not in INPUTS, "enable assertions and use a separate draft")
    doc = proposal(draft)
    _, lower = bind(doc)
    sources = {p.as_posix(): audit.digest(p) for p in [draft, *INPUTS]}
    modules = sorted(Path("analysis").glob("*.py"))+sorted(Path("analysis").glob("site_*.cpp"))
    key = sha256(json.dumps([sources, [(p.name, audit.digest(p)) for p in modules]],
                            sort_keys=True).encode()).hexdigest()
    for step in ("primary", "independent"):
        if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
            raise InterruptedError("stopped between upper-bound checks")
        marker = work/f"{key}.{step}.json" if work else None
        if marker and marker.is_file():
            require(read(marker) == {"signature": key, "stage": step}, "different stage receipt")
            print("Resuming after", step, flush=True)
            continue
        if step == "primary":
            cert.run("site_profile_cache", draft, "--proposal")
        else:
            cert.run("site_h596_upper", draft, "--independent")
        require(all(audit.digest(Path(k)) == v for k, v in sources.items()), "source changed during run")
        if marker:
            write_record(marker, {"signature": key, "stage": step})
        print("Checked", step, flush=True)
    coverage = replay(doc)
    require(all(audit.digest(Path(k)) == v for k, v in sources.items()), "source changed during replay")
    return dict(method="site-h596-exit-only-v1", mode="site", strict=True, verified=True,
                inherited_from=PREVIOUS.as_posix(), inherited=["p_star", "a_star.lower"],
                **cert.intersection(doc, lower), upper_replay=coverage, sources=sources)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("draft", type=Path)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", type=Path)
    mode.add_argument("--independent", action="store_true", help=argparse.SUPPRESS)
    args = ap.parse_args()
    require(__debug__, "assertions required")
    if args.independent:
        doc = proposal(args.draft)
        independent(doc, bind(doc)[0])
        return
    path = args.out or args.check
    require(path not in [args.draft, *INPUTS], "use a new path")
    result = verify(args.draft, path.with_suffix(".work") if args.out else None)
    if args.out and not path.exists():
        write_record(path, result)
    require(read(path) == result, "changed exit-only summary")
    print(result["a_star"], result["upper_replay"], audit.digest(path))


if __name__ == "__main__":
    main()
