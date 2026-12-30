"""Recheck finite H/T exits and selector tubes using integer graph elimination.

This program uses only standard-library Python and the separate C++ checker.
Run with the exit JSON and its matching tube JSON. Each verified numerator
is compared in its required direction, including rows that exceed one.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess


GRID = 1 << 96
WEIGHT = 1 << 64
SCALE = 1 << 128
METHOD = "site-integer-exit-replay-v1"
PREDECESSORS = {
    "H": {(0, -1): (1, 0, -1), (0, 0): (1, -1, 0),
          (1, 0): (0, 1, 0), (1, 1): (0, 0, 1)},
    "T": {(0, -2): (0, 1, -2), (0, -1): (0, 1, -1),
          (0, 1): (0, -1, 1), (0, 2): (0, -1, 2)},
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def neighbours(family, site):
    o, x, y = site
    if family == "H":
        d = 2*o-1
        return {(1-o, x, y), (1-o, x+d, y), (1-o, x, y+d)}
    return {(0, x+i, y+j) for i, j in ((0, 1), (0, -1), (1, -1), (1, -2), (-1, 1), (-1, 2))}


def mask_graph(family, mask, key):
    radius, low, high = mask
    root = (key[0], 0, 0)
    pred = PREDECESSORS[family][key]
    forbidden = (neighbours(family, pred) | {pred}) - {root}

    def inside(site):
        o, x, y = site
        if family == "H":
            return low <= y <= high and abs(2*x+y+o-root[0]) <= radius
        return low <= -x <= high and low <= x+y <= high and abs(2*x+y) <= radius

    adj, exterior = {}, defaultdict(list)
    queue, seen = [root], {root}
    for u in queue:
        adj[u] = set()
        for v in neighbours(family, u)-forbidden:
            if inside(v):
                adj[u].add(v)
                if v not in seen:
                    seen.add(v)
                    queue.append(v)
            else:
                exterior[v].append(u)
    entries = {}
    for z, parents in exterior.items():
        parents.sort(key=lambda v: (v[1], -v[2], v[0]))
        require(len(parents) == 1 or
                (family == "T" and len(parents) == 2 and parents[1] in adj[parents[0]]),
                "unexpected parent set")
        for i, u in enumerate(parents):
            entries[z, u] = (parents[0] if i else None), (z[0], u[2]-z[2])
    return root, forbidden, adj, entries


def restricted(family, adj, root, parent, closed, width):
    """Reconstruct the site set of the tube, keeping the original coordinates."""
    def axes(v):
        _, x, y = v
        if family == "H":
            return (y, -x), (x, -y), (x+y, x)
        return (-x, x+y), (x+y, -x), (-2*x-y, -x)

    axis = max(range(3), key=lambda i: abs(axes(parent)[i][0]))
    length, offset = axes(parent)[axis]
    lo, hi = sorted((0, length))
    selected = {}
    for v in adj:
        s, t = axes(v)[axis]
        center = round(Q(s*offset, length)) if length else 0
        if (v != closed and lo-width//2 <= s <= hi+width//2
                and center-width//2 <= t < center+width-width//2):
            selected[v] = s, t, v[0]
    if root not in selected:
        return {}, []
    queue, reached = [root], {root}
    for u in queue:
        for v in adj[u]:
            if v in selected and v not in reached:
                reached.add(v)
                queue.append(v)
    if parent not in reached:
        return {}, []
    return ({v: adj[v] & reached for v in reached},
            sorted(reached, key=selected.get, reverse=length >= 0))


def protocol(adj, order, root, charges, p, cap, upper):
    """Assign stable slots to future vertices, reusing a slot only after deletion."""
    require(len(order) == len(adj) and set(order) == set(adj) and root in adj,
            "invalid sweep order")
    require(0 < p < 1 and p.denominator < 2**64 and 0 < cap < 2**31-1, "bad sweep limits")
    rank = {v: i for i, v in enumerate(order)}
    last = {}
    for v, weights in charges.items():
        for closed, w in weights:
            require(v in adj and w > 0, "invalid charge")
            if closed is not None:
                require(closed in adj[v] and rank[closed] < rank[v], "late closure query")
                last[closed] = max(last.get(closed, -1), rank[v])
    boundary, pending, steps = {}, {}, []
    size = 1
    for i, v in enumerate(order):
        slot = boundary.pop(v, -1)
        targets = sorted((t for t in adj[v] if rank[t] > i), key=rank.get)
        for u in targets:
            if u not in boundary:
                free = set(range(23))-set(boundary.values())
                require(free, "future boundary too wide")
                boundary[u] = min(free)
        size = max(size, len(boundary))
        forward = sum(1 << boundary[u] for u in targets)
        physical = {j: sum(1 << boundary[t] for t in adj[u] if t in boundary)
                    for u, j in boundary.items()}
        terms = []
        for closed, w in charges.get(v, ()):
            x = -(-w*WEIGHT // 1) if upper else w*WEIGHT // 1
            require(0 <= x < 2**128, "selector does not fit")
            terms.extend([pending[closed] if closed is not None else 0, x >> 64, x % WEIGHT])
        pending = {u: flag for u, flag in pending.items() if last[u] > i}
        keep = sum(pending.values())
        flag = 0
        if v in last:
            free = {1, 2, 4, 8} - set(pending.values())
            require(free, "too many pending closures")
            flag = pending[v] = min(free)
        steps.append(([int(v == root), slot, forward, keep, flag, len(terms)//3, *terms], physical))
    require(not boundary and not pending, "unfinished queries")
    lines = [[size, len(order), int(upper), p.numerator, p.denominator, cap]]
    lines.extend(row+[edges.get(j, 0) for j in range(size)] for row, edges in steps)
    return "\n".join(" ".join(map(str, row)) for row in lines)+"\n"


def source_digest():
    base = Path(__file__)
    return sha256(b"".join(base.with_suffix(ext).read_bytes().replace(b"\r\n", b"\n")
                           for ext in (".py", ".cpp"))).hexdigest()


def run_sweep(payload, backend, work=None):
    digest = sha256((source_digest()+payload).encode("ascii")).hexdigest()
    env = os.environ.copy()
    env.pop("SITE_SWEEP_CHECKPOINT", None)
    if work is not None:
        work.mkdir(exist_ok=True, parents=True)
        env["SITE_SWEEP_CHECKPOINT"] = str((work/(digest+".bin")).resolve())
    result = subprocess.run([str(backend.resolve()), digest], input=payload, text=True,
                            stdout=subprocess.PIPE, env=env)
    if result.returncode == 2:
        raise InterruptedError("stop requested")
    result.check_returncode()
    hi, lo, peak = map(int, result.stdout.split())
    require(0 <= hi < 2**64 and 0 <= lo < 2**64 and peak > 0, "bad integer response")
    return (hi << 64) + lo, peak


def tasks(data, tubes, cap):
    """Validate incidences and charges without importing the producer."""
    family = data["family"]
    record, = data["results"].values()
    p, q = Q(record["p"]), Q(record["q"])
    mask = [record["mask"][k] for k in ("radius", "bottom", "top")]
    rule = {"T": "last-contact-cluster-v1", "H": "bk-induced-path-v1"}[family]
    require(data["method"] == "site-finite-box-v2" and record["complete"] is True
            and tubes["method"] == "site-selector-tubes-v1" and tubes["complete"] is True
            and tubes["family"] == family and tubes["mask"] == mask and Q(tubes["p"]) == p
            and tubes["scale"] == record["scale"] == SCALE and 1 <= tubes["width"] <= 24
            and record["frontier_pruning"] == tubes["frontier_pruning"] == "none"
            and record["exit_rule"] == tubes["exit_rule"] == rule and q > 1
            and record["rate_scale"] == (3 if family == "T" else 1), "incompatible replay pair")
    keys = list(PREDECESSORS[family])
    rows = record["rows"]
    factors = dict(zip(keys, map(Q, record["factors"]), strict=True))
    require(min(factors.values()) > 0 and len(rows) == 4
            and record["verified"] is (max(row["weight_upper_num"] for row in rows) < SCALE),
            "invalid weights or raw verdict")
    graphs = {}
    for key, row in zip(keys, rows):
        root, bad, adj, entries = mask_graph(family, mask, key)
        require(row["entrance"] == list(key) and row["root_vertex"] == list(root)
                and set(map(tuple, row["forbidden"])) == bad and row["vertices"] == len(adj)
                and row["edges"]*2 == sum(map(len, adj.values()))
                and row["paired_exits"] == sum(c is not None for c, _ in entries.values()),
                "wrong mask or selector count")
        charges = defaultdict(list)
        for (z, u), (closed, target) in entries.items():
            charges[u].append((closed, q**z[2]*factors[target]/factors[key]))
        # A descending horizontal cut is independent of the original
        # increasing H sweep and the oblique triangular sweep.
        order = sorted(adj, key=lambda v: (-v[2], -v[1], -v[0]))
        inp = protocol(adj, order, root, charges, p, cap, True)
        graphs[key] = root, adj, entries
        yield True, row["weight_upper_num"], inp
    for selector in tubes["selectors"]:
        key = tuple(selector["entrance"])
        root, adj, entries = graphs[key]
        parent = tuple(selector["parent"])
        closed, target = entries.pop((tuple(selector["site"]), parent))
        require(selector["target"] == list(target)
                and selector["closed"] == (list(closed) if closed is not None else None),
                "different tube selector")
        sub, order = restricted(family, adj, root, parent, closed, tubes["width"])
        inp = protocol(sub, order, root, {parent: [(None, Q(1))]}, p, cap, False) if sub else ""
        yield False, selector["num"], inp
    require(all(not entries for _, _, entries in graphs.values()), "missing selector")


def write_record(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")
    tmp.replace(path)


def replay(exit_path, tube_path, backend, out, cap, *, check=False):
    sources = [p.read_bytes() for p in (exit_path, tube_path)]
    inputs = [dict(source=p.name, sha256=sha256(raw).hexdigest())
              for p, raw in zip((exit_path, tube_path), sources)]
    data, tubes = map(json.loads, sources)
    total = 4+len(tubes["selectors"])
    header = dict(method=METHOD, inputs=inputs, checker_sha256=source_digest(), grid=GRID,
                  weight_grid=WEIGHT, max_states=cap, family=data["family"], p=tubes["p"],
                  mask=tubes["mask"], raw_verified=next(iter(data["results"].values()))["verified"])
    saved = json.loads(out.read_bytes()) if out.exists() else None
    if saved is not None:
        require(all(saved.get(k) == v for k, v in header.items())
                and len(saved["checks"]) <= total, "different replay input, source or cap")
    previous = saved["checks"] if saved is not None else []
    if check:
        require(len(previous) == total and saved["complete"] is True, "incomplete integer replay")
    report = dict(header, complete=False, checks=[])
    for i, (upper, expected, inp) in enumerate(tasks(data, tubes, cap)):
        digest = sha256(inp.encode("ascii")).hexdigest()
        if i < len(previous):
            num, peak = previous[i]["num"], previous[i]["peak"]
        else:
            num, peak = run_sweep(inp, backend, out.with_suffix(".work")) if inp else (0, 0)
        require(type(num) is int and type(expected) is int and type(peak) is int
                and 0 <= peak <= cap and bool(peak) == bool(inp) and num >= 0
                and (upper or 0 <= expected <= SCALE) and (inp or not num),
                "invalid replay numerator or peak")
        slack = (expected-num*(SCALE//GRID))*(1 if upper else -1)
        require(slack >= 0, f"integer bound does not certify entry {i}: {slack}")
        item = dict(upper=upper, protocol_sha256=digest, num=num, peak=peak, slack=slack)
        report["checks"].append(item)
        if i < len(previous):
            require(previous[i] == item, "incompatible replay checkpoint")
        else:
            write_record(out, report)
            if i < 4 or (i+1) % 64 == 0:
                print(f"{i+1}/{total} peak {peak} slack {slack}", flush=True)
    require(len(report["checks"]) == total, "wrong check count")
    report.update(complete=True, verified=True)
    if check:
        require(saved == report, "integer replay metadata mismatch")
    else:
        write_record(out, report)
    return report


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exit", type=Path)
    ap.add_argument("tubes", type=Path)
    ap.add_argument("--max-states", type=int)
    ap.add_argument("--backend", type=Path)
    dest = ap.add_mutually_exclusive_group(required=True)
    dest.add_argument("--out", type=Path)
    dest.add_argument("--check", type=Path)
    args = ap.parse_args()
    if args.check:
        args.max_states = json.loads(args.check.read_bytes())["max_states"]
    elif not args.backend or not args.max_states:
        ap.error("--out needs --backend and --max-states")
    report = replay(args.exit, args.tubes, args.backend, args.out or args.check,
                    args.max_states, check=bool(args.check))
    print("verified", len(report["checks"]), "peak", max(x["peak"] for x in report["checks"]),
          "raw verdict", report["raw_verified"])


if __name__ == "__main__":
    main()
