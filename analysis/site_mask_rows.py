"""Compute integer H exit sums from the geometry before the primary rows arrive.

The output holds directed numerators only. Use --compare with the finished
primary exit to verify all four inequalities. No tube bound is inferred here.
"""
import argparse
import json
import os
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

import site_exit_replay as sweep
from site_exit_replay import GRID, SCALE, require

METHOD = "site-integer-honeycomb-rows-v1"


def protocols(mask, p, q, weights, cap):
    require(len(mask) == 3 and mask[0] >= 1 and mask[1] < 0 < mask[2]
            and 0 < p < 1 < q and len(weights) == 4 and min(weights) > 0, "bad H input")
    factors = dict(zip(sweep.PREDECESSORS["H"], weights, strict=True))
    for key, weight in factors.items():
        root, _, adj, entries = sweep.mask_graph("H", mask, key)
        charges = defaultdict(list)
        for (site, parent), (closed, target) in entries.items():
            require(closed is None, "unexpected H closure")
            charges[parent].append((None, q**site[2]*factors[target]/weight))
        order = sorted(adj, key=lambda v: (v[2], v[1], v[0]), reverse=True)
        yield key, sweep.protocol(adj, order, root, charges, p, cap, True)


def run(mask, p, q, weights, cap, out, backend=None):
    code = sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")
                  + sweep.source_digest().encode("ascii")).hexdigest()
    header = {"method": METHOD, "family": "H", "mask": list(mask), "p": str(p), "q": str(q),
              "factors": list(map(str, weights)), "max_states": cap, "grid": GRID,
              "weight_grid": sweep.WEIGHT, "code_sha256": code}
    saved = json.loads(out.read_bytes()) if out.exists() else None
    previous = saved["rows"] if saved else []
    require(saved is None or (all(saved.get(k) == v for k, v in header.items())
                              and len(previous) <= 4), "different H row checkpoint")
    require(backend is not None or len(previous) == 4, "incomplete H row report")
    result = dict(header, complete=False, rows=[])
    for i, (key, payload) in enumerate(protocols(mask, p, q, weights, cap)):
        if i < len(previous):
            num, peak = previous[i]["num"], previous[i]["peak"]
        else:
            if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                raise InterruptedError("stopped between H rows")
            num, peak = sweep.run_sweep(payload, backend, out.with_suffix(".work"))
        require(type(num) is int and 0 < num < 2**128 and type(peak) is int and 0 < peak <= cap,
                "invalid H row")
        item = {"entrance": list(key), "protocol_sha256": sha256(payload.encode("ascii")).hexdigest(),
                "num": num, "peak": peak}
        result["rows"].append(item)
        if i < len(previous):
            require(item == previous[i], "wrong H row protocol")
        else:
            sweep.write_record(out, result)
            print(f"{i+1}/4 H row {key} peak {peak} numerator {num}", flush=True)
    result["complete"] = True
    if backend is None or (saved and saved["complete"]):
        require(result == saved, "wrong H row metadata")
    else:
        sweep.write_record(out, result)
    return result


def compare(path, primary):
    """Rebuild the independent inputs and compare with a complete v2 primary."""
    doc = json.loads(path.read_bytes())
    cap = doc["max_states"]
    rows = run(doc["mask"], Q(doc["p"]), Q(doc["q"]), list(map(Q, doc["factors"])), cap, path)
    source = json.loads(primary.read_bytes())
    record, = source["results"].values()
    require(source["method"] == "site-finite-box-v2" and source["family"] == "H"
            and record["complete"] is True and record["frontier_pruning"] == "none"
            and record["scale"] == SCALE and record["exit_rule"] == "bk-induced-path-v1"
            and record["rate_scale"] == 1 and record["backend_protocol"] == 3
            and [record["mask"][k] for k in ("radius", "bottom", "top")] == rows["mask"]
            and all(record[k] == rows[k] for k in ("p", "q", "factors")), "wrong H primary")
    slacks = []
    for item, row in zip(rows["rows"], record["rows"], strict=True):
        root, bad, adj, _ = sweep.mask_graph("H", rows["mask"], tuple(item["entrance"]))
        require(row["entrance"] == item["entrance"] and row["root_vertex"] == list(root)
                and set(map(tuple, row["forbidden"])) == bad and row["vertices"] == len(adj)
                and 2*row["edges"] == sum(map(len, adj.values())) and row["paired_exits"] == 0
                and type(row["weight_upper_num"]) is int, "wrong H row geometry")
        slacks.append(row["weight_upper_num"] - item["num"]*(SCALE//GRID))
    require(min(slacks) >= 0 and record["verified"] is all(r["weight_upper_num"] < SCALE
                                                          for r in record["rows"]), "wrong H bound or verdict")
    return slacks


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mask", type=int, nargs=3)
    ap.add_argument("--p", type=Q)
    ap.add_argument("--q", type=Q)
    ap.add_argument("--factors", type=Q, nargs=4)
    ap.add_argument("--max-states", type=int)
    ap.add_argument("--backend", type=Path)
    target = ap.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path)
    target.add_argument("--compare", type=Path, nargs=2, metavar=("REPORT", "PRIMARY"))
    args = ap.parse_args()
    if args.compare:
        print("H row slacks", *compare(*args.compare))
        return
    if not all((args.mask, args.p, args.q, args.factors, args.max_states, args.backend)):
        ap.error("need mask, p, q, factors, max-states and backend")
    try:
        run(args.mask, args.p, args.q, args.factors, args.max_states, args.out, args.backend)
    except InterruptedError:
        print("saved H row checkpoint for requeue", flush=True)
        return
    print("SHA256", sha256(args.out.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
