"""Check coverage of a plane certificate by independent integer replay reports.

Use after checking a cover, gate, rim or priced bracket.
This compares saved reports and inputs. Recomputing their integer transfers
requires the two replay drivers.
"""
import argparse
import json
from fractions import Fraction
from hashlib import file_digest, sha256
from pathlib import Path

from site_exit_replay import replay, require


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def check_cover_item(item, source, record):
    """Match both integer inequalities to the exact finite operator and vector."""
    slack = item["min_cross_product_slack"]
    family = record["family"]
    scale = 3 if family == "T" else 1
    lo, hi = (Fraction.from_float(float.fromhex(record[f"rho_{end}_hex"]))
              for end in ("lower", "upper"))
    require(item["method"] == "site-integer-cover-replay-v1" and item["verified"] is True
            and record["method"] == "site-transverse-cover-v1" and family in ("T", "H")
            and record["frontier_pruning"] == "none" and 0 < lo <= hi < 1
            and record["macroscopic_B_per_period"] == str(Fraction(1, scale))
            and item["occupation"] == record["p"] and item["source"] == source.name
            and item["grid"] == 2**62 and len(slack) == 2
            and all(type(x) is int and x >= 0 for x in slack)
            and item["branches"] == 2*record["total_states"]
            and all(item[k] == record[k] for k in
                    ("width", "family", "geometry_sha256", "states", "total_states"))
            and Fraction(item["rho_lower_per_B"]) == lo**scale
            and len(bytes.fromhex(item["table_sha256"])) == 32, "wrong quotient replay")


def priced_sources(record, checked):
    """Tie each of the four verified sweeps to a distinct successful job."""
    from site_price_transfer import verify_upper
    groups = verify_upper(record)
    original = record.get("original", record)
    ids = set()
    for f, (plan, first, second, *_) in zip(("H", "T"), groups, strict=True):
        sources = original["pairs"][f]["sources"]
        expected = sources[plan.as_posix()]
        require(digest(plan) == expected, "plan digest mismatch")
        for report in (first, second):
            _, job, entry = checked(report, sources[report.as_posix()])
            doc = json.loads(report.read_bytes())
            require(job not in ids and entry["plan"] == plan.as_posix()
                    and entry["plan_sha256"] == expected == doc["plan_sha256"]
                    and entry["family"] == f and entry["contraction"] is True
                    and entry["engine"] == doc["engine"], "unmatched price sweep job")
            ids.add(job)
    require(len(ids) == 4, "missing price jobs")
    return len(ids)


def remainder_sources(record, checked):
    """An extra T budget requires both implementations, even for a tiny fraction."""
    from site_priced_exit import checked as check_sweep
    require(record["rule"] == "triangular-priced-remainder-v1" and 0 < Fraction(record["fraction"]) < 1,
            "invalid mixed remainder")
    plan, first, second = record["sources"]
    proposal = Path(plan["path"])
    require(digest(proposal) == plan["sha256"], "wrong T price plan")
    ids, reports = set(), []
    for ref, engine in ((first, "pair"), (second, "integer")):
        path = Path(ref["path"])
        _, job, entry = checked(path, ref["sha256"])
        doc = check_sweep(proposal, path)
        require(job not in ids and entry["plan"] == proposal.as_posix()
                and entry["plan_sha256"] == plan["sha256"] == doc["plan_sha256"]
                and entry["family"] == doc["family"] == "T"
                and entry["engine"] == doc["engine"] == engine
                and entry["contraction"] is doc["verified"], "unmatched T budget job")
        ids.add(job)
        reports.append(doc)
    a, b = reports
    for x, y in zip(a["rows"], b["rows"], strict=True):
        require(x["prices_sha256"] == y["prices_sha256"]
                and x["upper_num"]*b["scale"] >= y["upper_num"]*a["scale"], "unconfirmed T budget")
    return len(ids)


def check_rmq(path, entry):
    """Bind one local or remote RMQ result to its saved status and logged digest."""
    base = path.parents[1]
    status = json.loads((base/"status.json").read_bytes())
    log = (base/"log.txt").read_text(encoding="utf-8").splitlines()
    sha = digest(path)
    require(status["state"] == "done" and status["exit_code"] == 0 and status["id"] == entry["id"]
            and path == Path(entry["path"]) and sha == entry["sha256"]
            and f"SHA256 {sha}" in log, "unsuccessful or unmatched RMQ job")


def check_lift_report(tube, path, entry):
    """An H lift uses only tube lower bounds. Authenticate its RMQ replay separately."""
    from site_lift_replay import replay as replay_lift
    check_rmq(path, entry)
    require(digest(tube) == entry["tube_sha256"], "unmatched RMQ H lift")
    report = replay_lift(tube, path, json.loads(path.read_bytes())["max_states"])
    return len(report["checks"])


def check_split_pair(primary, tube, rows, lift):
    """Check separately scheduled H rows and tubes as one exit replay."""
    from site_mask_rows import compare
    path = Path(rows["path"])
    require(rows["id"] != lift["id"] and path != Path(lift["path"])
            and digest(primary) == rows["primary_sha256"]
            and digest(tube) == rows["tube_sha256"] == lift["tube_sha256"], "wrong split H sources")
    check_rmq(path, rows)
    require(len(compare(path, primary)) == 4, "missing independent H rows")
    doc = json.loads(tube.read_bytes())
    record = json.loads(path.read_bytes())
    require(doc["p"] == record["p"] and doc["mask"] == record["mask"], "different split H geometry")
    return check_lift_report(tube, Path(lift["path"]), lift)


def check_rmq_exit(primary, tube, path, entry):
    """Require the same independent replay as a GPUQ exit, with its own RMQ receipt."""
    check_rmq(path, entry)
    doc = json.loads(path.read_bytes())
    require(digest(primary) == entry["primary_sha256"] and digest(tube) == entry["tube_sha256"],
            "wrong RMQ replay inputs")
    report = replay(primary, tube, None, path, doc["max_states"], check=True)
    return len(report["checks"])-4


def check_rmq_primary(path, entry):
    """Check the completed H result and its three-row prefix, never a timeout as evidence."""
    check_rmq(path, entry)
    prefix = Path(entry["prefix"])
    raw = prefix.read_bytes()
    first, last = json.loads(raw), json.loads(path.read_bytes())
    require(prefix != path and sha256(raw).hexdigest() == entry["prefix_sha256"]
            and first["method"] == last["method"] == "site-finite-box-v2"
            and first["family"] == last["family"] == "H"
            and len(first["results"]) == 1 and first["results"].keys() == last["results"].keys(),
            "wrong RMQ H source")
    original, = first["results"].values()
    record, = last["results"].values()
    require(original["complete"] is original["verified"] is False
            and record["complete"] is True and len(record["rows"]) == 4
            and record["frontier_pruning"] == "none" and record["exit_rule"] == "bk-induced-path-v1"
            and record["layout"] == "pair-cliques-v1" and "orbits" in record
            and original == {**{k: v for k, v in record.items() if k != "orbits"},
                             "rows": record["rows"][:3], "complete": False, "verified": False},
            "different RMQ H prefix or unfinished result")
    log = (path.parents[1]/"log.txt").read_text(encoding="utf-8").splitlines()
    expected = entry["snapshot_sha256"]
    require(len(bytes.fromhex(expected)) == 32
            and "importing 3 complete rows "+entry["prefix_sha256"] in log
            and any(line.startswith("imported sweep "+record["calculation_id"][:24]+".row3.")
                    and line.endswith(".sweep "+expected) for line in log), "unmatched RMQ H restart")


def coverage(certificate, audit, reports):
    """Require an exact digest match for every quotient and (exit, tube) pair."""
    data = json.loads(certificate.read_bytes())
    index = json.loads(audit.read_bytes())
    interpolated = []
    outer = data["method"] == "site-outer-hexagon-v1"
    mixture = data["T"].get("priced_remainder") if outer else None
    if mixture is not None:
        require(data["T"]["extension_rule"] == "increasing-tube-tails-v1", "unexpected T budget")
    additional = []
    lifted = None
    if outer:
        if "lift_h" in data["H"]:
            lifted = data["H"]["lift_h"]
            require(lifted["rule"] == "honeycomb-reach-power-v1", "wrong H lift")
        for family in ("H", "T"):
            move = data[family]
            if "mask_rule" in move or "mask_inputs" in move:
                require(move.get("mask_rule") == "same-mask-young-v1" and len(move.get("mask_inputs", [])) == 2,
                        "missing full-mask interpolation inputs")
                additional.append(move["mask_inputs"])
    if data["method"] == "site-rim-tube-interpolation-v1" or (outer and "tube_pair" in data["T"]):
        interpolated = data["T"]["tube_pair"]
        require(len(interpolated) == 2, "missing interpolation sources")
    pricing = data["pricing"] if data["method"] == "site-priced-bracket-v1" else None
    if pricing is not None and "original" in pricing:
        offer = json.loads(Path(pricing["pairs"]["H"]["paths"][3]).read_bytes())
        if "lower_h" in offer:
            lifted = offer["lower_h"]
            require(lifted["rule"] == "honeycomb-priced-remainder-v1", "unknown H priced remainder")
    if outer or interpolated or pricing is not None or data["method"] in (
            "site-two-bit-gate-v1", "site-visible-rim-v1", "site-rim-both-down-v1"):
        parent = Path(data["certificate"])
        require(data["verified"] is True and digest(parent) == data["certificate_sha256"],
                "contact certificate source mismatch")
        data = json.loads(parent.read_bytes())
    require(data["method"] == "site-plane-crossover-cover-v1" and data["verified"] is True
            and index["method"] == "site-cover-and-exit-audit", "wrong certificate or audit")
    evidence = {}
    for job in index["jobs"]:
        if job["state"] == "COMPLETED" and job["exit_code"] == 0:
            for entry in job["files"]:
                path = Path(entry["path"])
                require(path not in evidence, "ambiguous job output")
                evidence[path] = entry["sha256"], job["id"], entry
    used = set()

    def evidence_for(path, expected=None):
        require(path in evidence, f"no completed job for {path}")
        sha, job, entry = evidence[path]
        require((expected is None or sha == expected) and digest(path) == sha,
                f"audit digest mismatch: {path}")
        require(json.loads((path.parents[1]/"exit.json").read_bytes())["exit_code"] == 0,
                f"unsuccessful job: {job}")
        used.add(job)
        return sha, job, entry

    def checked(path, expected=None):
        return evidence_for(path, expected)[0]

    primaries = {}
    for entry in index.get("rmq_primaries", []):
        path = Path(entry["path"])
        require(path not in evidence and path not in primaries, "ambiguous RMQ primary")
        primaries[path] = entry
    active_primary = []

    def primary_digest(path, expected):
        if path not in primaries:
            return checked(path, expected)
        entry = primaries[path]
        require(entry["sha256"] == expected, "wrong RMQ primary digest")
        check_rmq_primary(path, entry)
        active_primary.append(entry["id"])
        return expected

    priced = priced_sources(pricing, evidence_for) if pricing is not None else 0
    if mixture is not None:
        priced = remainder_sources(mixture, evidence_for)
    covers, pairs = {}, {}
    tube_files = [Path(z["path"]) for z in interpolated]
    tube_key = [checked(path, ref["sha256"]) for path, ref in zip(tube_files, interpolated, strict=True)]
    for name, entry in data["sources"].items():
        path = Path(name)
        if entry["kind"] == "cover":
            sha = checked(path, entry["sha256"])
            require(sha not in covers, "repeated quotient")
            covers[sha] = path
        else:
            require(entry["kind"] == "reweighted", "need a paired exit and selector source")
            sha = primary_digest(path, entry["sha256"])
            proof = entry["proof"]
            tube = Path(proof["tubes"])
            key = sha, checked(tube, proof["tubes_sha256"])
            require(key not in pairs, "repeated exit pair")
            pairs[key] = path, tube
    for source, tube in additional:
        a, b = Path(source["path"]), Path(tube["path"])
        key = primary_digest(a, source["sha256"]), checked(b, tube["sha256"])
        require(key not in pairs, "repeated mask interpolation pair")
        pairs[key] = a, b
    require(covers and pairs, "expected both kinds of evidence")
    standalone = {}
    if lifted:
        tube = Path(lifted["path"])
        sha = checked(tube, lifted["sha256"])
        needs_lift = not any(tube == b for _, b in pairs.values())
        matches = [j for j in index.get("rmq_lifts", []) if j["tube_sha256"] == sha and Path(j["path"]) in reports]
        if needs_lift and matches:
            require(len(matches) == 1, "ambiguous standalone H lift")
            standalone[Path(matches[0]["path"])] = tube, matches[0]
        elif needs_lift:
            # A report on this tube can also include four unused full-mask
            # rows at its lower occupation. Authenticate both files anyway.
            matches = []
            for path in reports:
                report = json.loads(path.read_bytes())
                if (report["method"] == "site-integer-exit-replay-v1"
                        and report["inputs"][1]["sha256"] == sha):
                    matches.append(report["inputs"][0]["sha256"])
            require(len(matches) == 1, "missing or ambiguous H lift replay")
            rows = [path for path, (h, _, _) in evidence.items() if h == matches[0]]
            require(len(rows) == 1, "missing or ambiguous H lift rows")
            pairs[checked(rows[0], matches[0]), sha] = rows[0], tube
    total_covers, total_pairs = len(covers), len(pairs)
    tables, selectors = {}, 0
    rmq, rmq_rows, rmq_exits = [], [], []
    pending = set(reports)
    require(len(pending) == len(reports), "repeated replay report")
    full = [entry for entry in index.get("rmq_exits", []) if Path(entry["path"]) in pending]
    require(len({Path(entry["path"]) for entry in full}) == len(full), "ambiguous RMQ replay")
    for entry in full:
        path = Path(entry["path"])
        key = entry["primary_sha256"], entry["tube_sha256"]
        require(key in pairs and path not in evidence, "wrong or duplicate RMQ replay pair")
        selectors += check_rmq_exit(*pairs.pop(key), path, entry)
        pending.remove(path)
        rmq_exits.append(entry["id"])
    for rows in index.get("rmq_rows", []):
        path = Path(rows["path"])
        if path not in pending:
            continue
        key = rows["primary_sha256"], rows["tube_sha256"]
        matches = [j for j in index.get("rmq_lifts", [])
                   if j["tube_sha256"] == key[1] and Path(j["path"]) in pending]
        require(key in pairs and len(matches) == 1, "missing or ambiguous split H replay")
        lift, = matches
        selectors += check_split_pair(*pairs.pop(key), rows, lift)
        pending.difference_update((path, Path(lift["path"])))
        rmq.append(lift["id"])
        rmq_rows.append(rows["id"])
    for path in reports:
        if path not in pending:
            continue
        if path in standalone:
            tube, entry = standalone.pop(path)
            selectors += check_lift_report(tube, path, entry)
            rmq.append(entry["id"])
            continue
        checked(path)
        report = json.loads(path.read_bytes())
        if report["method"] == "site-integer-tube-pair-v1":
            from site_tube_replay import replay as tube_replay
            require(tube_key and [v["sha256"] for v in report["inputs"]] == tube_key,
                    "wrong or duplicate tube interpolation report")
            tube_replay(tube_files, path, report["max_states"])
            selectors += len(report["checks"])//2
            tube_key.clear()
            continue
        if report["method"] == "site-integer-exit-replay-v1":
            key = tuple(v["sha256"] for v in report["inputs"])
            require(key in pairs, "wrong or duplicate exit replay pair")
            a, b = pairs.pop(key)
            replay(a, b, None, path, report["max_states"], check=True)
            selectors += len(report["checks"])-4
            continue
        require(report["method"] == "site-cover-replay-batch-v1" and report["complete"] is True,
                "incomplete quotient replay")
        matched = False
        # Some batches include earlier probes not used by this certificate.
        for inp, item in zip(report["inputs"], report["checks"], strict=True):
            require(inp == {"source": item["source"], "sha256": item["sha256"]},
                    "inconsistent quotient batch")
            if item["sha256"] not in covers:
                continue
            source = covers.pop(item["sha256"])
            check_cover_item(item, source, json.loads(source.read_bytes()))
            key = item["table_sha256"]
            shape = item["geometry_sha256"], item["total_states"]
            require(tables.setdefault(key, shape) == shape, "inconsistent replay table")
            matched = True
        require(matched, "unrelated quotient report")
    require(not covers and not pairs and not tube_key and not standalone,
            f"missing integer reports: {covers}, {pairs}, {tube_key}, {standalone}")
    states = sum(n for _, n in tables.values())
    summary = {"jobs": sorted(used), "quotient_vectors": total_covers, "tables": len(tables),
               "states": states, "branches": 2*states, "rows": 4*total_pairs, "selectors": selectors}
    ids = rmq+rmq_rows+rmq_exits+active_primary
    require(len(set(ids)) == len(ids), "reused RMQ identity")
    if active_primary:
        summary["rmq_primaries"] = active_primary
    if rmq:
        summary["rmq_lifts"] = rmq
    if rmq_rows:
        summary["rmq_rows"] = rmq_rows
    if rmq_exits:
        summary["rmq_exits"] = rmq_exits
    if priced:
        summary.update(priced_sweeps=priced, priced_rows=2*priced)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("reports", type=Path, nargs="+")
    args = parser.parse_args()
    print(json.dumps(coverage(args.certificate, args.audit, args.reports), indent=2))


if __name__ == "__main__":
    main()
