"""Apply the contact comparison before summing the finite exit probabilities.

The proposal uses tube probabilities for choosing weights only. A sweep starts
from a saved exact plan, regenerates the charges twice and uses no tube data.
The two backends eliminate sites in different orders and use different grids.
See reports/site_crossover_certificate.md, Section 6.4.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path

import site_exit_replay as integer
from site_certificate_crosscheck import row_proof
from site_crossover_certificate import reciprocal_log_bound
from site_exit_tubes import METHOD as TUBES, selector_bounds, selectors
from site_induced_exit import CLUSTER_RULE, RULE, entrance_types, row_graph
from site_parent_relations import forms, selector_prices
from site_strip_certify import SCALE, connection_sum, write_json_atomic


PLAN = "site-contact-charges-v1"
METHOD = "site-priced-exit-v1"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def parameters(family, mask, p, tilt, weights):
    require(family in ("H", "T") and len(mask) == 3 and all(type(k) is int for k in mask)
            and mask[0] >= 1 and mask[1] < 0 < mask[2] and 0 < p < 1 and tilt > 1
            and len(weights) == 4 and min(weights) > 0, "invalid priced mask")
    rule = RULE if family == "H" else CLUSTER_RULE
    return dict(family=family, p=str(p), q=str(tilt), rate_scale=1 if family == "H" else 3,
                mask=dict(type="aligned", radius=mask[0], bottom=mask[1], top=mask[2]),
                factors=list(map(str, weights)), exit_rule=rule)


def support(record, tube, upper):
    details, links = {}, {}
    kernel, _ = selector_bounds(
        record["family"], record, tube, upper, bridges=links, support=details, chains=True,
        next_steps=True, parent_relations=True, local_paths=True, joint_contacts=True,
        contact_profiles=True, branch_caps=True)
    return kernel, details["parents"], links


def propose(tubes, tilt, weights, *, multiplier=None):
    """Use a fixed vector and choose between proved T rebates locally."""
    f, p, mask = tubes["family"], Q(tubes["p"]), tubes["mask"]
    record = parameters(f, mask, p, tilt, weights)
    x = [10**10]*4 if multiplier is None else multiplier
    require(len(x) == 4 and all(type(a) is int and a > 0 for a in x), "bad multipliers")
    # The artificial upper bound just allows selector_bounds to extract the
    # geometry and proposal masses. No claim about these upper rows is saved.
    ymax = max(abs(k) for k in mask)*2+2
    ceiling = len(tubes["selectors"])*Q(tilt)**ymax*max(weights)/min(weights)
    kernel, parents, _ = support(record, tubes, [ceiling]*4)
    duals = []
    for row, law in zip(kernel, parents, strict=True):
        terms = forms(row, law, Q(1), tilt, p)
        _, known, switches = terms
        amounts, dual = {}, []
        for key, switch in switches.items():
            # Each switch is a linear shift on unweighted probabilities.
            limit = switch.limit(x, amounts)
            if limit and sum(a*known[k]/law.base[k] for k, a in switch.shift) < 0:
                dual.append([*key, limit])
                amounts[key] = limit
        duals.append(dual)
    return dict(method=PLAN, family=f, mask=mask, p=str(p), tilt=str(tilt),
                weights=list(map(str, weights)), multiplier=x, parent_dual=duals)


def reconstruct(plan):
    """Return (geometry, selector identities, charges) in the four entrance rows."""
    if not __debug__:
        raise RuntimeError("the arithmetic cross-check requires enabled assertions")
    f, mask = plan["family"], plan["mask"]
    p, q, x = Q(plan["p"]), Q(plan["tilt"]), plan["multiplier"]
    weights = list(map(Q, plan["weights"]))
    require(plan["method"] == PLAN and len(x) == 4 and all(type(a) is int and a > 0 for a in x)
            and len(plan["parent_dual"]) == 4, "wrong charge proposal")
    r = parameters(f, mask, p, q, weights)
    cell, types = entrance_types(f, r["exit_rule"])
    # A zero array asks the common geometry and arithmetic routines for
    # coefficients only. There are no input probabilities in a sweep.
    from site_exit_tubes import plan as tube_spec
    skeleton, tasks = tube_spec(f, mask, p, 1, 1)
    require(skeleton["method"] == TUBES, "wrong selector method")
    skeleton.update(complete=True, selectors=[])
    for key, z, u, closed, target, _ in tasks:
        skeleton["selectors"].append(dict(entrance=list(key), site=list(z), parent=list(u),
                                          closed=None if closed is None else list(closed),
                                          target=list(target), num=0, peak=0))
    kernel, parents, links = support(r, skeleton, [Q()]*4)
    proof = dict(links, remainder_rule="max-over-selectors-v1", overlap_rule="contact-branch-caps-v1",
                 ratio="1", tilt=str(q), multiplier=x, parent_dual=plan["parent_dual"],
                 remainder=["0"]*4, row_upper=["0"]*4, one_step_verified=False)
    r.update(rows=[], verified=False)
    work, independent = [], []
    for i, key in enumerate(types):
        root, forbidden, graph = row_graph(cell, types, key, *mask)
        entries = list(selectors(f, graph))
        r["rows"].append(dict(entrance=list(key), root_vertex=list(root), forbidden=list(forbidden),
                              vertices=len(graph[0]), edges=len(graph[1]),
                              paired_exits=sum(c is not None for _, _, c, _ in entries)))
        terms = forms(kernel[i], parents[i], Q(1), q, p)
        values = selector_prices(terms, parents[i], p, x, plan["parent_dual"][i])
        costs = [a*b/x[i] for a, b in zip(values, parents[i].base, strict=True)]
        require(len(costs) == len(entries) and min(costs) >= 0 and max(costs) > 0, "bad prices")
        work.append((root, graph, entries, costs))
    row_proof(f, r, dict(kind="reweighted", proof=proof), [Q()]*4,
              charge_plan=(skeleton, independent))
    require(independent == [v[-1] for v in work], "independent charge check failed")
    return work


def integer_payload(plan, index, row, cap):
    root, graph, entries, values = row
    f = plan["family"]
    key = list(integer.PREDECESSORS[f])[index]
    other, _, adj, expected = integer.mask_graph(f, plan["mask"], key)
    require(other == root and set(adj) == set(graph[0])
            and set(graph[1]) == {(u, v) for u in adj for v in adj[u] if u < v},
            "different mask graph")
    charges = defaultdict(list)
    for (z, u, closed, target), value in zip(entries, values, strict=True):
        require(expected.pop((z, u)) == (closed, target), "different selector")
        if value:
            charges[u].append((closed, value))
    require(not expected, "lost selector")
    order = sorted(adj, key=lambda v: (-v[2], -v[1], -v[0]))
    return integer.protocol(adj, order, root, charges, Q(plan["p"]), cap, True)


def pair_sum(plan, row, backend, cap, checkpoint):
    root, (vertices, edges, _), entries, values = row
    weights, conditional = defaultdict(Q), defaultdict(list)
    for (_, u, closed, _), amount in zip(entries, values, strict=True):
        if closed is None:
            weights[u] += amount
        elif amount:
            conditional[u].append((closed, amount))
    return connection_sum(vertices, edges, weights, Q(plan["p"]), upper=True, max_states=cap,
                          coordinate=2 if plan["family"] == "H" else -2, backend=backend,
                          root=root, conditional=conditional, checkpoint_path=checkpoint,
                          pair_masses=bool(backend), cliques=bool(backend))


def sweep(plan_path, out, engine, cap, backend=None, *, check=False):
    raw = plan_path.read_bytes()
    plan = json.loads(raw)
    jobs = reconstruct(plan)
    require(0 < cap < 2**31-1 and engine in ("integer", "pair", "python"), "bad sweep limits")
    require(check or (backend is None) == (engine == "python"), "missing or unexpected backend")
    grid = integer.GRID if engine == "integer" else SCALE
    src = sha256()
    files = [Path(__file__)] + [Path(__file__).with_name(n) for n in
                               ("site_induced_exit.py", "site_exit_tubes.py", "site_parent_relations.py",
                                "site_exit_bridges.py", "site_contact_profiles.py",
                                "site_certificate_crosscheck.py", "site_exit_replay.py",
                                "site_strip_certify.py", "strip_decay.py")]
    if engine == "integer":
        src.update(integer.source_digest().encode())
    elif engine == "pair":
        files += [Path(__file__).with_name(n) for n in ("site_frontier.cpp", "site_pair_masses.hpp")]
    for path in files:
        src.update(path.read_bytes().replace(b"\r\n", b"\n"))
    header = dict(method=METHOD, mode="site", family=plan["family"], p=plan["p"], mask=plan["mask"],
                  tilt=plan["tilt"], rate_scale=1 if plan["family"] == "H" else 3,
                  plan_sha256=sha256(raw).hexdigest(), code_sha256=src.hexdigest(),
                  engine=engine, scale=grid, frontier_pruning="none", max_states=cap)
    saved = json.loads(out.read_bytes()) if out.exists() else {}
    require(not saved or (all(saved.get(k) == v for k, v in header.items())
                          and len(saved["rows"]) <= 4), "wrong pricing checkpoint")
    previous = saved.get("rows", [])
    require(not check or len(previous) == 4, "incomplete price report")
    result = dict(header, rows=[], complete=False, verified=False)
    signature = sha256(json.dumps(header, sort_keys=True).encode("ascii")).hexdigest()
    work = out.with_suffix(".work")/signature[:24]
    for i, row in enumerate(jobs):
        payload = integer_payload(plan, i, row, cap)
        digest = sha256(payload.encode("ascii")).hexdigest()
        prices = sha256(repr([(e, str(v)) for e, v in zip(*row[2:], strict=True)]).encode()).hexdigest()
        if i < len(previous):
            num, peak = previous[i]["upper_num"], previous[i]["peak"]
        else:
            work.mkdir(exist_ok=True, parents=True)
            if engine == "integer":
                num, peak = integer.run_sweep(payload, backend, work)
            else:
                num, peak = pair_sum(plan, row, backend, cap, work/f"row{i}.json")
        require(type(num) is int and num > 0 and type(peak) is int and 0 < peak <= cap,
                "invalid price result")
        entry = dict(entrance=list(list(integer.PREDECESSORS[plan["family"]])[i]),
                     protocol_sha256=digest, prices_sha256=prices, selectors=len(row[2]),
                     upper_num=num, peak=peak)
        signature = sha256((signature+json.dumps(entry, sort_keys=True)).encode("ascii")).hexdigest()
        entry["prefix_sha256"] = signature
        result["rows"].append(entry)
        if i < len(previous):
            require(previous[i] == entry, "inconsistent price checkpoint")
        else:
            write_json_atomic(out, result)
            print(f"{i+1}/4 {entry['entrance']} upper {float(Q(num, grid))} peak {peak}", flush=True)
            if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                raise InterruptedError("stop after charged row")
    result.update(complete=True, verified=all(v["upper_num"] < grid for v in result["rows"]))
    if check or saved.get("complete"):
        require(result == saved, "price report metadata mismatch")
    else:
        write_json_atomic(out, result)
    return result


def checked(plan_path, report):
    spec = json.loads(report.read_bytes())
    return sweep(plan_path, report, spec["engine"], spec["max_states"], check=True)


def combine(records):
    """Combine two complementary plane lower rates checked by both sweeps."""
    require(len(records) == 2, "need both families")
    pairs, exp_rates = {}, {}
    for plan, primary, secondary in records:
        a, b = (checked(plan, file) for file in (primary, secondary))
        f = a["family"]
        require(f not in pairs and a["verified"] and b["verified"]
                and {a["engine"], b["engine"]} == {"pair", "integer"}, "missing independent contraction")
        require(all(x["prices_sha256"] == y["prices_sha256"]
                    for x, y in zip(a["rows"], b["rows"], strict=True)), "different coefficients")
        exact, floating = (a, b) if a["engine"] == "integer" else (b, a)
        require(all(v["upper_num"]*(SCALE//integer.GRID) <= w["upper_num"]
                    for v, w in zip(exact["rows"], floating["rows"], strict=True)),
                "integer check did not certify every floating bound")
        exp_rates[f] = Q(a["tilt"])**a["rate_scale"]
        pairs[f] = dict(occupation=a["p"], exp_rate=str(exp_rates[f]),
                        sources={path.as_posix(): sha256(path.read_bytes()).hexdigest()
                                 for path in (plan, primary, secondary)})
    require(set(pairs) == {"H", "T"} and sum(Q(t["occupation"]) for t in pairs.values()) >= 1,
            "insufficient occupation sum")
    lower = min(exp_rates.values())
    return dict(method="site-priced-upper-v1", verified=True, pairs=pairs,
                upper_exact=f"1/log({lower})", upper=reciprocal_log_bound(lower, lower=False))


def save(path, value):
    if path.exists():
        require(json.loads(path.read_bytes()) == value, "choose a new output path")
    else:
        write_json_atomic(path, value)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    commands = ap.add_subparsers(dest="task", required=True)
    a = commands.add_parser("propose")
    a.add_argument("tubes", type=Path)
    a.add_argument("tilt", type=Q)
    a.add_argument("weights", type=Q, nargs=4)
    a.add_argument("--out", type=Path, required=True)
    b = commands.add_parser("sweep")
    b.add_argument("plan", type=Path)
    b.add_argument("--engine", choices=("integer", "pair", "python"), required=True)
    b.add_argument("--max-states", type=int, required=True)
    b.add_argument("--backend", type=Path)
    b.add_argument("--out", type=Path, required=True)
    c = commands.add_parser("check")
    c.add_argument("plan", type=Path)
    c.add_argument("report", type=Path)
    d = commands.add_parser("combine")
    d.add_argument("--pair", nargs=3, action="append", type=Path, required=True,
                   metavar=("PLAN", "PRODUCER", "REPLAY"))
    d.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.task == "propose":
        plan = propose(json.loads(args.tubes.read_bytes()), args.tilt, args.weights)
        reconstruct(plan)
        save(args.out, plan)
        print(args.out, sha256(args.out.read_bytes()).hexdigest())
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
