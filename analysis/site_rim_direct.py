"""Price every H selector with its five-contact envelope before summation.

The plan specifies rational prices. No sampled or restricted probabilities
are used in reconstruct(), in either deterministic sweep or in combine().
The T partner uses the existing site_priced_exit protocol and last contacts.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path

import site_exit_replay as integer
from site_exit_tubes import plan as tube_spec, selectors
from site_induced_exit import entrance_types, row_graph
import site_priced_exit as direct
from site_priced_exit import require, save
from site_crossover_certificate import reciprocal_log_bound
import site_rim_bound as rim
from site_rim_crosscheck import h_rows
from site_strip_certify import SCALE, write_json_atomic


PLAN = "site-direct-rim-prices-v1"
METHOD = "site-direct-rim-sweep-v1"
UPPER = "site-direct-rim-upper-v1"
FIELDS = ("mask", "p", "tilt", "weights", "multiplier", "parent_dual", "tables", "envelope")


def reconstruct(plan):
    """Build the mask and compare both rational charge vectors, including zeroes."""
    if not __debug__:
        raise RuntimeError("the arithmetic cross-check requires enabled assertions")
    require(plan["method"] == PLAN and plan["family"] == "H"
            and set(plan) == {"method", "family", *FIELDS}, "invalid direct rim plan")
    mask, p, tilt = plan["mask"], Q(plan["p"]), Q(plan["tilt"])
    x = plan["multiplier"]
    rec = direct.parameters("H", mask, p, tilt, list(map(Q, plan["weights"])))
    rec.update(scale=SCALE, rows=[])
    cell, types = entrance_types("H")
    skeleton, tasks = tube_spec("H", mask, p, 1, 1)
    skeleton.update(complete=True, selectors=[
        dict(entrance=list(key), site=list(z), parent=list(u), closed=None, target=list(t), num=0, peak=0)
        for key, z, u, _, t, _ in tasks])
    kernel, parents, links = direct.support(rec, skeleton, [Q()]*4)
    bridges = links["bridges"]
    roots, sets, work = [], [], []
    for i, key in enumerate(types):
        root, forbidden, graph = row_graph(cell, types, key, *mask)
        entries = list(selectors("H", graph))
        items = [v for v in skeleton["selectors"] if v["entrance"] == list(key)]
        require([(tuple(v["site"]), tuple(v["parent"]), None, tuple(v["target"])) for v in items]
                == entries, "inconsistent selector identities")
        rec["rows"].append(dict(entrance=list(key), root_vertex=list(root), forbidden=list(forbidden),
                                vertices=len(graph[0]), edges=len(graph[1]), paired_exits=0))
        rim.check_faces(set(graph[0]), root, bridges[i])
        rel = (*parents[i].relations, *rim.neighbours_of_parent(bridges[i], items, root))
        parents[i] = parents[i]._replace(relations=rel)
        roots.append(root)
        sets.append(items)
        work.append((root, graph, entries))
    rates, groups = rim.model(kernel, parents, bridges, sets, roots, p, tilt, faces=True)
    require(rates and all(groups), "missing interior profiles")
    # The base tilt is arbitrary: it cancels in the price. Set it to the
    # requested tilt so that there is no occupation or likelihood shift.
    rows = rim.priced_rows(kernel, parents, p, tilt, tilt, rates, groups, plan["tables"], x,
                           plan["parent_dual"], plan["envelope"], individual=True, words=True)
    witness = dict(plan, grid=rim.GRID, ratio="1", envelope_rule="per-contact-v1",
                   payment_rule=rim.WORD_RULE, interior_rule=rim.FACE_RULE)
    move = dict(exit_occupation=str(p), bridges=bridges, selector_witness=witness,
                reach_rule="reflected-two-neighbours-v1")
    other = h_rows(rec, skeleton, move, direct=True)
    jobs = []
    for i, ((known, values), law, row) in enumerate(zip(rows, parents, work, strict=True)):
        costs = [v*w/x[i] for v, w in zip(values, law.base, strict=True)]
        require(not any(known) and costs == other[i] and len(costs) == len(row[2])
                and min(costs) >= 0 and max(costs) > 0, "different direct rim charges")
        jobs.append((*row, costs))
    return jobs


def source_digest(engine):
    names = ["site_rim_direct.py", "site_rim_bound.py", "site_rim_crosscheck.py",
             "site_gate_bound.py", "site_gate_crosscheck.py", "site_priced_exit.py",
             "site_certificate_crosscheck.py", "site_exit_replay.py", "site_exit_tubes.py",
             "site_induced_exit.py", "site_strip_certify.py", "strip_decay.py",
             "site_parent_relations.py", "site_exit_bridges.py", "site_contact_profiles.py"]
    names.extend(["site_exit_replay.cpp"] if engine == "integer"
                 else ["site_frontier.cpp", "site_pair_masses.hpp"])
    h = sha256()
    for name in names:
        h.update(Path(__file__).with_name(name).read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def sweep(plan_path, out, engine, cap, backend=None, *, check=False, jobs=None):
    require(engine in ("pair", "integer") and type(cap) is int and 0 < cap < 2**31-1,
            "bad direct rim sweep parameters")
    require(check or backend is not None, "missing sweep backend")
    raw = plan_path.read_bytes()
    plan = json.loads(raw)
    if jobs is None:
        jobs = reconstruct(plan)
    grid = integer.GRID if engine == "integer" else SCALE
    header = dict(method=METHOD, family="H", mode="site", engine=engine, p=plan["p"], mask=plan["mask"],
                  tilt=plan["tilt"], plan_sha256=sha256(raw).hexdigest(), rate_scale=1,
                  code_sha256=source_digest(engine), frontier_pruning="none", scale=grid, max_states=cap)
    saved = json.loads(out.read_bytes()) if out.exists() else None
    previous = saved["rows"] if saved is not None else []
    require(saved is None or (all(saved[k] == v for k, v in header.items()) and len(previous) <= 4),
            "wrong direct rim checkpoint")
    require(len(jobs) == 4 and (not check or len(previous) == 4), "missing direct rim rows")
    result = dict(header, rows=[], complete=False, verified=False)
    signature = sha256(json.dumps(header, sort_keys=True).encode()).hexdigest()
    work = out.with_suffix(".work")/signature[:24]
    for i, job in enumerate(jobs):
        payload = direct.integer_payload(plan, i, job, cap)
        terms = [(a, str(b)) for a, b in zip(*job[2:], strict=True)]
        if i < len(previous):
            value, peak = previous[i]["upper_num"], previous[i]["peak"]
        elif engine == "integer":
            value, peak = integer.run_sweep(payload, backend, work)
        else:
            value, peak = direct.pair_sum(plan, job, backend, cap, work/f"row{i}.json")
        require(type(value) is int and value > 0 and type(peak) is int and 0 < peak <= cap,
                "invalid direct rim row")
        entry = dict(entrance=list(list(integer.PREDECESSORS["H"])[i]), upper_num=value, peak=peak,
                     protocol_sha256=sha256(payload.encode()).hexdigest(), selectors=len(terms),
                     prices_sha256=sha256(repr(terms).encode()).hexdigest())
        signature = sha256((signature+json.dumps(entry, sort_keys=True)).encode()).hexdigest()
        entry["prefix_sha256"] = signature
        result["rows"].append(entry)
        if i < len(previous):
            require(entry == previous[i], "changed direct rim row")
        else:
            write_json_atomic(out, result)
            print(f"{i+1}/4 {entry['entrance']} upper {float(Q(value, grid))} peak {peak}", flush=True)
            if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                raise InterruptedError("stopped after direct rim row")
    result.update(complete=True, verified=all(r["upper_num"] < grid for r in result["rows"]))
    if check or (saved is not None and saved["complete"]):
        require(saved == result, "different direct rim verdict")
    else:
        write_json_atomic(out, result)
    return result


def checked(plan_path, report, *, jobs=None):
    info = json.loads(report.read_bytes())
    return sweep(plan_path, report, info["engine"], info["max_states"], check=True, jobs=jobs)


def combine(groups):
    """Match both direct H sweeps and both T last-contact sweeps to their plans."""
    require(len(groups) == 2, "need one group per family")
    pairs = {}
    for plan, primary, secondary in groups:
        raw = plan.read_bytes()
        data = json.loads(raw)
        f = data["family"]
        require(f in ("H", "T") and f not in pairs, "missing or repeated family")
        if f == "H":
            jobs = reconstruct(data)
            a, b = (checked(plan, path, jobs=jobs) for path in (primary, secondary))
        else:
            a, b = (direct.checked(plan, path) for path in (primary, secondary))
        require(a["engine"] == "pair" and b["engine"] == "integer" and a["verified"] and b["verified"]
                and a["plan_sha256"] == b["plan_sha256"] == sha256(raw).hexdigest(),
                "need two verified contractions")
        for x, y in zip(a["rows"], b["rows"], strict=True):
            require(x["prices_sha256"] == y["prices_sha256"]
                    and y["upper_num"]*SCALE <= x["upper_num"]*integer.GRID, "unconfirmed direct row")
        rate = Q(data["tilt"])**(3 if f == "T" else 1)
        pairs[f] = dict(occupation=data["p"], exp_rate=str(rate),
                        sources={p.as_posix(): sha256(p.read_bytes()).hexdigest()
                                 for p in (plan, primary, secondary)})
    require(sum(Q(r["occupation"]) for r in pairs.values()) >= 1, "insufficient occupation sum")
    lower = min(Q(r["exp_rate"]) for r in pairs.values())
    return dict(method=UPPER, verified=True, pairs=pairs, upper_exact=f"1/log({lower})",
                upper=reciprocal_log_bound(lower, lower=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    cmd = ap.add_subparsers(dest="task", required=True)
    a = cmd.add_parser("plan")
    a.add_argument("proposal", type=Path)
    a.add_argument("--out", type=Path, required=True)
    b = cmd.add_parser("sweep")
    b.add_argument("plan", type=Path)
    b.add_argument("--engine", choices=("integer", "pair"), required=True)
    b.add_argument("--max-states", type=int, required=True)
    b.add_argument("--backend", type=Path, required=True)
    b.add_argument("--out", type=Path, required=True)
    c = cmd.add_parser("check")
    c.add_argument("plan", type=Path)
    c.add_argument("report", type=Path)
    d = cmd.add_parser("combine")
    d.add_argument("--pair", nargs=3, action="append", type=Path, required=True,
                   metavar=("PLAN", "PRODUCER", "REPLAY"))
    d.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.task == "plan":
        proposal = json.loads(args.proposal.read_bytes())
        plan = dict(method=PLAN, family="H", **{key: proposal[key] for key in FIELDS})
        jobs = reconstruct(plan)
        for i, row in enumerate(jobs):
            direct.integer_payload(plan, i, row, 10**8)
        save(args.out, plan)
        print("checked charges", [len(row[-1]) for row in jobs], sha256(args.out.read_bytes()).hexdigest())
    elif args.task == "combine":
        result = combine(args.pair)
        save(args.out, result)
        print("a* upper", result["upper"])
    else:
        data = (checked(args.plan, args.report) if args.task == "check" else
                sweep(args.plan, args.out, args.engine, args.max_states, args.backend))
        print("priced sweep", data["engine"], "contracted", data["verified"],
              "peak", max(x["peak"] for x in data["rows"]))


if __name__ == "__main__":
    main()
