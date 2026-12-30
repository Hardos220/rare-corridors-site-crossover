"""Independent two-sided integer enclosures for interpolation tube inputs."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path

import site_exit_replay as sweep
from site_exit_replay import GRID, SCALE, require


METHOD = "site-integer-tube-pair-v1"


def tasks(docs, cap):
    left, right = docs
    require(Q(1, 4) <= Q(left["p"]) < Q(right["p"]) <= Q(3, 4)
            and left["width"] == right["width"] and left["mask"] == right["mask"],
            "different tube graphs or unordered occupations")
    for doc in docs:
        require(doc["method"] == "site-selector-tubes-v1" and doc["family"] == "T"
                and doc["complete"] is True and doc["frontier_pruning"] == "none"
                and doc["scale"] == SCALE and doc["exit_rule"] == "last-contact-cluster-v1"
                and 1 <= doc["width"] <= 24 and 1 <= doc["max_states"] <= 500000,
                "wrong interpolation source")
    graphs = {key: sweep.mask_graph("T", left["mask"], key) for key in sweep.PREDECESSORS["T"]}
    for pair in zip(left["selectors"], right["selectors"], strict=True):
        first, other = pair
        require(dict(first, num=other["num"], peak=other["peak"]) == other, "different selectors")
        root, _, adj, entries = graphs[tuple(first["entrance"])]
        parent = tuple(first["parent"])
        closed, target = entries.pop((tuple(first["site"]), parent))
        require(first["target"] == list(target)
                and first["closed"] == (list(closed) if closed else None), "wrong selector")
        sub, order = sweep.restricted("T", adj, root, parent, closed, left["width"])
        n = len(sub)
        require(0 < n <= 400, "unsupported tube size")
        for doc, item in zip(docs, pair, strict=True):
            m = item["num"]
            require(type(m) is int and 0 < m <= SCALE and 1 <= item["peak"] <= doc["max_states"],
                    "invalid lower bound or peak")
            hi = min(Q(1), Q(m+1, SCALE)*2**44/(2**44-n*(doc["max_states"]+1)))
            for up in (False, True):
                payload = sweep.protocol(sub, order, root, {parent: [(None, Q(1))]}, Q(doc["p"]), cap, up)
                yield payload, up, (hi if up else Q(m, SCALE))
    require(not any(v[-1] for v in graphs.values()), "missing selector")


def replay(files, out, cap, backend=None):
    raw = [p.read_bytes() for p in files]
    docs = [json.loads(b) for b in raw]
    total = 4*len(docs[0]["selectors"])
    inputs = [dict(source=p.name, sha256=sha256(b).hexdigest()) for p, b in zip(files, raw, strict=True)]
    code = sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")
                  + sweep.source_digest().encode("ascii")).hexdigest()
    header = dict(method=METHOD, inputs=inputs, code_sha256=code, max_states=cap, scale=GRID)
    saved = json.loads(out.read_bytes()) if out.exists() else None
    previous = saved["checks"] if saved is not None else []
    require(saved is None or (all(saved[k] == v for k, v in header.items())
                              and len(previous) <= total), "wrong tube checkpoint")
    require(backend is not None or len(previous) == total > 0, "missing tube checks")
    report = dict(header, checks=[], complete=False, verified=False)
    signature = sha256(json.dumps(header, sort_keys=True).encode("ascii")).hexdigest()
    for i, (payload, up, limit) in enumerate(tasks(docs, cap)):
        if i < len(previous):
            value, peak = previous[i]["num"], previous[i]["peak"]
        else:
            value, peak = sweep.run_sweep(payload, backend, out.with_suffix(".work"))
        require(type(value) is int and type(peak) is int and 0 < peak <= cap and 0 < value <= GRID,
                "invalid integer tube result")
        slack = (limit.numerator*GRID-value*limit.denominator)*(1 if up else -1)
        require(slack >= 0, f"tube bound failed at {i}")
        if up:
            require(report["checks"][-1]["num"] <= value, "inverted interval")
        entry = dict(num=value, peak=peak, upper=up, slack=slack,
                     protocol_sha256=sha256(payload.encode("ascii")).hexdigest())
        signature = sha256((signature+json.dumps(entry, sort_keys=True)).encode("ascii")).hexdigest()
        entry["prefix_sha256"] = signature
        report["checks"].append(entry)
        if i < len(previous):
            require(previous[i] == entry, "changed integer tube checkpoint")
        elif (i+1) % 16 == 0 or i+1 == total:
            sweep.write_record(out, report)
            if (i+1) % 128 == 0 or i+1 == total:
                print(f"{i+1}/{total} tube checks", flush=True)
            if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                raise InterruptedError("stopped after tube batch")
    require(len(report["checks"]) == total > 0, "incomplete tube sweep")
    report.update(complete=True, verified=True)
    if backend is None or (saved and saved["complete"]):
        require(saved == report, "wrong tube replay verdict")
    else:
        sweep.write_record(out, report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs=2)
    parser.add_argument("--max-states", type=int)
    parser.add_argument("--backend", type=Path)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path)
    target.add_argument("--check", type=Path)
    args = parser.parse_args()
    if args.check:
        if args.backend or args.max_states:
            parser.error("--check uses saved limits and no backend")
        args.max_states = json.loads(args.check.read_bytes())["max_states"]
    elif not args.backend or not args.max_states:
        parser.error("--out needs --backend and --max-states")
    report = replay(args.files, args.out or args.check, args.max_states, args.backend)
    print("verified tube bounds", len(report["checks"]), "peak", max(v["peak"] for v in report["checks"]))


if __name__ == "__main__":
    main()
