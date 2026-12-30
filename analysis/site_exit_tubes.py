"""Lower bounds for individual exit selectors in a finite site mask.

A connecting path inside any induced subgraph of the mask is sufficient.
Use a narrow strip from the root to each parent. Only the graph size and
the quality of the lower bound depend on this choice of strip.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path

from site_exit_bridges import (bridge_plan, chain_discounts, continuation_cost, continuation_rules,
                               discounts, local_discounts)
from site_induced_exit import (CLUSTER_RULE, RULE, cluster_selectors, entrance_types,
                               row_graph)
from site_parent_relations import parent_row, parent_witness
from site_strip_certify import Preempted, SCALE, adjacency, connection_sum, write_json_atomic


METHOD = "site-selector-tubes-v1"


def selectors(family, graph):
    if family == "T":
        yield from cluster_selectors(*graph)
        return
    # Only the single-predecessor honeycomb entrance rule is supported.
    seen = set()
    for u, sites in graph[2].items():
        for z in sites:
            if z in seen:
                raise ValueError("expected one parent per honeycomb exit")
            seen.add(z)
            yield z, u, None, (z[0], u[2]-z[2])


def tube(family, graph, root, parent, closed, width):
    """Select an induced subgraph and relabel it bijectively for the sweep."""
    if closed == root:
        return None

    def projections(v):
        _, x, y = v
        if family == "H":
            return ((y, -x), (x, -y), (x+y, x))
        a, b = -x, x+y
        return ((a, b), (b, a), (a-b, a))

    directions = projections(parent)
    axis = max(range(3), key=lambda i: abs(directions[i][0]))
    length, offset = directions[axis]
    remap = {}
    for v in graph[0]:
        if v == closed:
            continue
        a, b = projections(v)[axis]
        if not min(length, 0)-width//2 <= a <= max(length, 0)+width//2:
            continue
        center = round(Fraction(a*offset, length)) if length else 0
        if 0 <= b-center+width//2 < width:
            remap[v] = v[0], a, b
    if len(set(remap.values())) != len(remap) or root not in remap or parent not in remap:
        raise ValueError("inconsistent tube projection")
    edges = [(remap[u], remap[v]) for u, v in graph[1] if u in remap and v in remap]
    # The sweep may end with an empty cut between disconnected components.
    # Keep the component of the root, or return zero if it misses the parent.
    adj = {v: [] for v in remap.values()}
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    queue = [remap[root]]
    active = set(queue)
    for u in queue:
        for v in adj[u]:
            if v not in active:
                active.add(v)
                queue.append(v)
    if remap[parent] not in active:
        return None
    return queue, [(u, v) for u, v in edges if u in active], remap[root], remap[parent]


def plan(family, mask, p, width, cap):
    if (family not in ("T", "H") or not 0 < p < 1 or not 1 <= width <= 24
            or not 0 < cap or len(mask) != 3 or not (mask[0] >= 1 and mask[1] < 0 < mask[2])):
        raise ValueError("invalid selector input")
    rule = CLUSTER_RULE if family == "T" else RULE
    cell, types = entrance_types(family, rule)
    data = dict(method=METHOD, family=family, mask=list(mask), p=str(p), width=width,
                max_states=cap, exit_rule=rule, frontier_pruning="none", scale=SCALE)
    digest = hashlib.sha256(json.dumps(data, sort_keys=True).encode())
    tasks = []
    for key in types:
        root, _, graph = row_graph(cell, types, key, *mask)
        for z, u, closed, target in selectors(family, graph):
            subgraph = tube(family, graph, root, u, closed, width)
            item = key, z, u, closed, target, subgraph
            digest.update(json.dumps(item, separators=(",", ":")).encode())
            tasks.append(item)
    data["geometry_sha256"] = digest.hexdigest()
    return data, tasks


def validate(data, spec, tasks, *, partial=False):
    records = data["selectors"]
    if (any(data.get(k) != v for k, v in spec.items()) or len(records) > len(tasks)
            or (not partial and (len(records) != len(tasks) or data.get("complete") is not True))):
        raise ValueError("different or incomplete selector calculation")
    for task, r in zip(tasks, records, strict=not partial):
        key, z, u, closed, target, graph = task
        if (r.get("entrance") != list(key) or r.get("site") != list(z)
                or r.get("parent") != list(u) or r.get("target") != list(target)
                or r.get("closed") != (None if closed is None else list(closed))
                or type(r.get("num")) is not int or not 0 <= r["num"] <= SCALE
                or (graph is None and r["num"]) or type(r.get("peak")) is not int
                or not 0 <= r["peak"] <= spec["max_states"]):
            raise ValueError("invalid selector lower bound")


def calculate(family, mask, p, width, cap, backend, out, *, resume_from=None):
    spec, tasks = plan(family, mask, p, width, cap)
    data = dict(spec, complete=False, selectors=[])
    checkpoint = out if out.exists() else resume_from
    if checkpoint is not None:
        data = json.loads(checkpoint.read_bytes())
        validate(data, spec, tasks, partial=True)
        if checkpoint != out:
            write_json_atomic(out, data)
    records = data["selectors"]
    stop = os.getenv("RMQ_STOP_FILE")
    progress = os.getenv("RMQ_PROGRESS_FILE")
    for key, z, u, closed, target, graph in tasks[len(records):]:
        if stop and Path(stop).exists():
            raise Preempted
        num = peak = 0
        if graph is not None:
            vertices, edges, root, parent = graph
            num, peak = connection_sum(vertices, edges, {parent: Fraction(1)}, p,
                                       upper=False, root=root, coordinate=1,
                                       backend=backend, max_states=cap)
        # For a second parent this is the lower bound in the graph with
        # the first removed. The verifier separately multiplies by 1-p.
        records.append(dict(entrance=list(key), site=list(z), parent=list(u),
                            closed=None if closed is None else list(closed),
                            target=list(target), num=num, peak=peak))
        data["complete"] = len(records) == len(tasks)
        write_json_atomic(out, data)
        if len(records) % 32 == 0 or data["complete"]:
            message = f"{len(records)}/{len(tasks)} {family} selectors"
            print(message, flush=True)
            if progress:
                Path(progress).write_text(message, encoding="utf-8")
    validate(data, spec, tasks)
    return data


def selector_bounds(family, record, tubes, upper, *, bridges=None, support=None, local=False,
                    chains=False, next_steps=False, parent_relations=False, local_paths=False,
                    joint_contacts=False, contact_profiles=False, branch_caps=False,
                    contact_p=None):
    """Return lower masses indexed by (next type, height) and row remainders."""
    p, q = Fraction(record["p"]), Fraction(record["q"])
    # A downward shift must rebuild *all* contact discounts, including the
    # short paths outside the five-contact profiles. The tube law stays at p.
    s = p if contact_p is None else contact_p
    if not 0 < s <= p or (s != p and not branch_caps):
        raise ValueError("invalid contact occupation")
    mask = tuple(record["mask"][name] for name in ("radius", "bottom", "top"))
    spec, tasks = plan(family, mask, p, tubes["width"], tubes["max_states"])
    validate(tubes, spec, tasks)
    if record["exit_rule"] != spec["exit_rule"]:
        raise ValueError("different entrance rules")
    cell, types = entrance_types(family, record["exit_rule"])
    index = {key: i for i, key in enumerate(types)}
    weights = list(map(Fraction, record["factors"]))
    kernel = [defaultdict(Fraction) for _ in types]
    caps = [defaultdict(Fraction) for _ in types]
    pieces = [[] for _ in types]
    reduction = [{} for _ in types]
    secondary = [{} for _ in types]
    rules = [{} for _ in types]
    saved = [Fraction() for _ in types]
    parents = [] if parent_relations else None
    if branch_caps and not contact_profiles:
        raise ValueError("branch caps require contact profiles")
    if contact_profiles and not joint_contacts:
        raise ValueError("contact profiles require joint contacts")
    if joint_contacts and not local_paths:
        raise ValueError("simultaneous contacts require local paths")
    if local_paths and not parent_relations:
        raise ValueError("local paths require parent relations")
    if parent_relations and not next_steps:
        raise ValueError("parent relations require next steps")
    if next_steps and not chains:
        raise ValueError("next steps require contact chains")
    if (local or chains) and (bridges is None or support is None):
        raise ValueError("local overlap requires both bridge and support checks")
    if bridges is not None:
        bridges["bridges"] = []
        for i, key in enumerate(types):
            root, _, graph = row_graph(cell, types, key, *mask)
            entries = list(selectors(family, graph))
            witness = bridge_plan(family, cell, root, graph, entries)
            if chains:
                single = {} if next_steps else None
                paths = {} if local_paths else None
                reduction[i], secondary[i] = chain_discounts(
                    family, cell, root, graph, entries, witness, s, single, local_paths=paths,
                    joint=joint_contacts, profiles=contact_profiles)
                if next_steps:
                    rules[i] = continuation_rules(family, cell, entries, witness, reduction[i],
                                                  single, s, index, weights, local_paths=paths)
                    if parent_relations:
                        parents.append(parent_row(entries, witness, rules[i], index, weights, i, q,
                                                  branch_nbr=adjacency(cell) if branch_caps else None))
            elif local:
                reduction[i], secondary[i] = local_discounts(
                    family, cell, root, graph, entries, witness, p)
            else:
                reduction[i] = discounts(family, witness, p)
            bridges["bridges"].append(witness)
    for item, task in zip(tubes["selectors"], tasks, strict=True):
        i = index[tuple(item["entrance"])]
        j = index[tuple(item["target"])]
        h = item["site"][2]
        probability = Fraction(item["num"], SCALE)
        if item["closed"] is not None:
            probability *= 1-p
        # Keep keys with zero lower bound: they are still possible places
        # to put the remainder of this row.
        mass = probability * q**h * weights[j]/weights[i]
        discounts_here = reduction if item["closed"] is None else secondary
        discount = discounts_here[i].get(tuple(item["site"]), 0)
        group = j, h
        if next_steps:
            rule = rules[i].get(tuple(item["site"])) if item["closed"] is None else None
            group = j, h, rule, 1-discount
            if parent_relations:
                group += (len(pieces[i]),)
        if support is not None:
            sub = task[-1]
            fixed = 1 if sub is None or sub[2] == sub[3] else 2
            pieces[i].append((group, item["num"], item["closed"] is not None,
                               0 if sub is None else len(sub[0])-fixed, fixed,
                               (1-discount)*q**h*weights[j]/weights[i]))
        kernel[i][group] += mass * (1-discount)
        saved[i] += mass * discount
        caps[i][group] = max(caps[i][group], 1-discount)
    # The unknown part keeps its original mass bound. The optional
    # support check also applies the discount at its worst destination.
    rest = [u - sum(row.values()) - s for u, row, s in zip(upper, kernel, saved, strict=True)]
    if bridges is not None:
        bridges["saved_lower"] = list(map(str, saved))
    if len(rest) != len(kernel) or min(rest) < 0 or any(not row for row in kernel):
        raise ValueError("inconsistent selector and row bounds")
    if support is not None:
        support.update(kernel=kernel, caps=caps, known=[u-d for u, d in zip(upper, rest, strict=True)],
                       pieces=pieces, next_steps=next_steps, parents=parents)
    return kernel, rest


def row_operators(kernel, rest, ratio, *, caps=None):
    """For each row return coefficients of the linear part and maximum."""
    if ratio <= 0:
        raise ValueError("positive tilt ratio required")
    result = []
    for i, (row, residual) in enumerate(zip(kernel, rest, strict=True)):
        fixed = [Fraction()] * len(kernel)
        extra = [Fraction()] * len(kernel)
        for (j, h), lower in row.items():
            factor = ratio**h
            fixed[j] += lower * factor
            limit = 1 if caps is None else caps[i][j, h]
            if not 0 < limit <= 1:
                raise ValueError("invalid selector support")
            extra[j] = max(extra[j], residual * factor * limit)
        result.append((fixed, extra))
    return result


def image(operators, x):
    """Upper image under a change of tilt and positive entrance weights."""
    if len(x) != len(operators) or min(x) <= 0:
        raise ValueError("positive test vector required")
    return [sum(c*y for c, y in zip(fixed, x, strict=True)) + max(c*y for c, y in zip(extra, x, strict=True))
            for fixed, extra in operators]


def step_operators(kernel, rest, ratio, tilt, p):
    """Keep distinct continuation rules in both the known and residual terms."""
    if ratio <= 0 or not 0 < p < 1:
        raise ValueError("invalid next-step comparison")
    operators = []
    for row, remainder in zip(kernel, rest, strict=True):
        grouped = {}
        for (j, h, rule, cap), mass in row.items():
            if not 0 < cap <= 1 or mass < 0 or remainder < 0:
                raise ValueError("invalid next-step mass")
            # The kernel includes the old contact factor. Undo it exactly
            # before taking a minimum of the two bounds on the same selector.
            a, b = grouped.get((j, rule, cap), (0, 0))
            factor = ratio**h
            grouped[j, rule, cap] = a+factor*mass/cap, max(b, factor*remainder)
        terms = []
        for (j, rule, cap), (mass, worst) in grouped.items():
            alternative = None
            if rule is not None:
                a, b, c = continuation_cost(rule, p, tilt)
                if min(a, b, c) < 0:
                    raise ValueError("negative continuation charge")
                alternative = a, b, rule[2][0][0], c, rule[2][1][0]
            terms.append((j, cap, alternative, mass, worst))
        operators.append(terms)
    return operators


def step_image(operators, x):
    if len(x) != len(operators) or min(x) <= 0:
        raise ValueError("positive test vector required")
    y = []
    for row in operators:
        value = extra = Fraction()
        for j, cap, alternative, mass, worst in row:
            cost = cap*x[j]
            if alternative is not None:
                a, b, k, c, l = alternative
                cost = min(cost, a*x[j]+b*x[k]+c*x[l])
            value += cost*mass
            extra = max(extra, cost*worst)
        y.append(value+extra)
    return y


def test_ratio(q, kernel, rest, ratio, *, caps=None, step_p=None, parents=None, saved=None):
    """Try positive integer multipliers; only accept a strict rational image."""
    if q*ratio <= 1:
        return None
    if parents is not None:
        return parent_witness(q, kernel, rest, ratio, step_p, parents, saved)
    if step_p is None:
        operators = row_operators(kernel, rest, ratio, caps=caps)
        apply = image
    else:
        operators = step_operators(kernel, rest, ratio, q*ratio, step_p)
        apply = step_image
    x = [1]*len(kernel)
    for _ in range(24):
        y = apply(operators, x)
        if all(a < b for a, b in zip(y, x, strict=True)):
            return dict(tilt=str(q*ratio), ratio=str(ratio), multiplier=x,
                        row_upper=[str(a/b) for a, b in zip(y, x, strict=True)])
        if all(a >= b for a, b in zip(y, x, strict=True)):
            return None
        norm = max(y)
        x = [int(10**10*a/norm)+1 for a in y]
    return None


def refine(q, kernel, rest, *, caps=None, step_p=None, parents=None, saved=None):
    """Find and verify an exact strict upper image. No optimality is assumed."""
    unit = 10**6
    if parents is not None and saved is not None:
        proof = parent_witness(q, kernel, rest, Fraction(saved["ratio"]), step_p, parents, saved)
        if proof is None:
            raise ValueError("parent tilt mismatch")
        return proof

    def attempt(m):
        return test_ratio(q, kernel, rest, Fraction(m, unit), caps=caps, step_p=step_p,
                          parents=parents)

    best = attempt(unit)
    lo, hi = unit, 2*unit
    if not best:
        # A failed raw contraction can sometimes be recovered at a
        # slightly smaller tilt. Only a successful witness is returned.
        hi = unit
        step = 1
        while q*(unit-step) > unit:
            lo = unit-step
            best = attempt(lo)
            if best:
                break
            hi = lo
            step *= 2
        if not best:
            raise ValueError("inconclusive selector refinement")
    while hi-lo > 1:
        mid = (lo+hi)//2
        candidate = attempt(mid)
        if candidate:
            best = candidate
            lo = mid
        else:
            hi = mid
    return best


def checked_refinement(path, tube_path, *, bridges=False, support=None, local=False, chains=False,
                       next_steps=False, parent_relations=False, local_paths=False,
                       joint_contacts=False, contact_profiles=False, branch_caps=False, saved=None):
    """Validate both finite inputs and reconstruct the rational witness."""
    from plane_rate_summary import validate_exit_record

    data = json.loads(path.read_bytes())
    record, = data["results"].values()
    f = data["family"]
    p, q = Fraction(record["p"]), Fraction(record["q"])
    upper = validate_exit_record(data, path, f, p, q, record, rows_only=True)
    raw = tube_path.read_bytes()
    tubes = json.loads(raw)
    overlap = {} if bridges else None
    kernel, rest = selector_bounds(f, record, tubes, upper, bridges=overlap, support=support,
                                   local=local, chains=chains, next_steps=next_steps,
                                   parent_relations=parent_relations, local_paths=local_paths,
                                    joint_contacts=joint_contacts, contact_profiles=contact_profiles,
                                    branch_caps=branch_caps)
    proof = refine(q, kernel, rest, caps=None if support is None else support["caps"],
                   step_p=p if next_steps else None,
                   parents=support["parents"] if parent_relations else None, saved=saved)
    if support is not None:
        proof["remainder_rule"] = "max-over-selectors-v1"
    if branch_caps:
        proof["overlap_rule"] = "contact-branch-caps-v1"
    elif contact_profiles:
        proof["overlap_rule"] = "contact-profiles-v1"
    elif joint_contacts:
        proof["overlap_rule"] = "contact-joint-reach-v1"
    elif local_paths:
        proof["overlap_rule"] = "contact-local-paths-v1"
    elif parent_relations:
        proof["overlap_rule"] = "contact-parent-relations-v1"
    elif next_steps:
        proof["overlap_rule"] = "contact-continuations-v1"
    elif chains:
        proof["overlap_rule"] = "contact-chains-v1"
    elif local:
        proof["overlap_rule"] = "local-steps-v1"
    if bridges:
        proof.update(overlap)
    proof.update(tubes=tube_path.as_posix(), tubes_sha256=hashlib.sha256(raw).hexdigest(),
                 one_step_verified=record["verified"], remainder=list(map(str, rest)))
    return f, p, Fraction(proof["tilt"]), record["rate_scale"], proof


def replay_tubes(path, out, backend):
    d = json.loads(path.read_bytes())
    rebuilt = calculate(d["family"], d["mask"], Fraction(d["p"]), d["width"],
                        d["max_states"], backend, out)
    if (rebuilt["geometry_sha256"] != d["geometry_sha256"]
            or len(rebuilt["selectors"]) != len(d["selectors"])
            or any(a["num"] < b["num"] for a, b in zip(rebuilt["selectors"], d["selectors"], strict=True))):
        raise ValueError("recomputed tube does not certify the stored lower bound")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=["T", "H"])
    parser.add_argument("--exit", dest="mask", type=int, nargs=3, required=True)
    parser.add_argument("--p", type=Fraction, required=True)
    parser.add_argument("--width", type=int, required=True)
    parser.add_argument("--max-states", type=int, required=True)
    parser.add_argument("--backend", type=Path, required=True)
    parser.add_argument("--resume-from", type=Path,
                        help="import a compatible selector prefix if --out does not exist")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = calculate(args.family, args.mask, args.p, args.width, args.max_states,
                     args.backend, args.out, resume_from=args.resume_from)
    print("complete", data["complete"], "peak", max(r["peak"] for r in data["selectors"]))


if __name__ == "__main__":
    main()
