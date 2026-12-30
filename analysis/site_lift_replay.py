"""Integer check of an H lift, independent of any full exit sum at the lower p."""
import argparse
import json
import os
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

import site_exit_replay as sweep
from site_exit_replay import GRID, SCALE, require

METHOD = "site-integer-honeycomb-lift-v1"


def tasks(doc, cap):
    """Rebuild all H selector incidences, then sweep only the induced tubes."""
    p, width = Q(doc["p"]), doc["width"]
    require(doc["method"] == "site-selector-tubes-v1" and doc["family"] == "H"
            and doc["complete"] is True and doc["frontier_pruning"] == "none"
            and doc["exit_rule"] == "bk-induced-path-v1" and doc["scale"] == SCALE
            and 0 < p < 1 and 1 <= width <= 24 and 0 < cap < 2**31-1, "wrong H lift source")
    graphs = {key: sweep.mask_graph("H", doc["mask"], key) for key in sweep.PREDECESSORS["H"]}
    for item in doc["selectors"]:
        key = tuple(item["entrance"])
        require(key in graphs, "unknown H entrance")
        root, _, adj, entries = graphs[key]
        parent = tuple(item["parent"])
        entry = entries.pop((tuple(item["site"]), parent), None)
        require(entry == (None, tuple(item["target"])) and item["closed"] is None,
                "different or repeated H selector")
        sub, order = sweep.restricted("H", adj, root, parent, None, width)
        require(type(item["num"]) is int and 0 <= item["num"] <= SCALE
                and type(item["peak"]) is int and 0 <= item["peak"] <= doc["max_states"]
                and (sub or not item["num"]), "invalid H tube bound")
        yield sweep.protocol(sub, order, root, {parent: [(None, Q(1))]}, p, cap, False) if sub else ""
    require(not any(g[-1] for g in graphs.values()), "missing H selector")


def replay(tube, out, cap, backend=None, workers=1, progress=None):
    raw = tube.read_bytes()
    doc = json.loads(raw)
    code = sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")
                  + sweep.source_digest().encode("ascii")).hexdigest()
    header = {"method": METHOD, "source": tube.name, "sha256": sha256(raw).hexdigest(),
              "code_sha256": code, "max_states": cap, "grid": GRID}
    payloads = list(tasks(doc, cap))
    total = len(payloads)
    saved = json.loads(out.read_bytes()) if out.exists() else None
    previous = saved["checks"] if saved is not None else []
    require(workers >= 1 and total and len(previous) <= total and
            (saved is None or all(saved.get(k) == v for k, v in header.items())), "wrong H lift checkpoint")
    require(backend is not None or len(previous) == total, "missing H lift checks")
    report = dict(header, checks=[], verified=False, complete=False)

    def calculate(i):
        if i < len(previous):
            return previous[i]["num"], previous[i]["peak"]
        work = out.with_suffix(".work")/str(i)
        return sweep.run_sweep(payloads[i], backend, work) if payloads[i] else (0, 0)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for start in range(0, total, 4*workers):
            indices = range(start, min(start+4*workers, total))
            for i, (num, peak) in zip(indices, pool.map(calculate, indices), strict=True):
                require(type(num) is int and 0 <= num <= GRID and type(peak) is int and 0 <= peak <= cap
                        and bool(peak) == bool(payloads[i]) and (payloads[i] or not num), "bad H replay value")
                slack = num*(SCALE//GRID) - doc["selectors"][i]["num"]
                require(slack >= 0, f"H lift bound failed at {i}")
                entry = {"num": num, "peak": peak, "slack": slack,
                         "protocol_sha256": sha256(payloads[i].encode("ascii")).hexdigest()}
                if i < len(previous):
                    require(entry == previous[i], "changed H lift check")
                report["checks"].append(entry)
            done = len(report["checks"])
            if done > len(previous):
                sweep.write_record(out, report)
                message = f"{done}/{total} H lift selectors"
                print(message, flush=True)
                if progress:
                    Path(progress).write_text(message, encoding="ascii")
                if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                    raise InterruptedError("stopped after H lift batch")
    report.update(complete=True, verified=True)
    if backend is None or (saved and saved["complete"]):
        require(saved == report, "wrong H lift verdict")
    else:
        sweep.write_record(out, report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tube", type=Path)
    parser.add_argument("--backend", type=Path)
    parser.add_argument("--max-states", type=int)
    parser.add_argument("--workers", type=int, default=1)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--check", type=Path)
    target.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.check:
        if args.backend or args.max_states:
            parser.error("--check uses the saved cap and no backend")
        args.max_states = json.loads(args.check.read_bytes())["max_states"]
    elif not args.backend or not args.max_states:
        parser.error("--out requires --backend and --max-states")
    # The child processes would otherwise overwrite each other's progress.
    report = replay(args.tube, args.out or args.check, args.max_states, args.backend,
                    args.workers, os.environ.pop("RMQ_PROGRESS_FILE", None))
    print("verified H lift", len(report["checks"]), "peak", max(r["peak"] for r in report["checks"]),
          "min slack", min(r["slack"] for r in report["checks"]))
    print("SHA256", sha256((args.out or args.check).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
