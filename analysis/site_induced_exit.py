"""Weighted site exits using a shortest path or an explored cluster.

When a path arrives at z from x, no subsequent vertex can be adjacent to
x. For a group of possible predecessors use the intersection of their
closed neighbourhoods (except z). With --last-contact, reveal the cluster
inside the mask and use a reached parent of each exterior site instead.
See reports/site_crossover_certificate.md.
"""
from fractions import Fraction
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import math
import os

from site_strip_certify import (
    CHECKPOINT_VERSION, METHOD, SCALE, Preempted, adjacency, aligned_graph,
    connection_sum, grouped_weights, honeycomb, triangular_primitive,
    sweep_order, write_json_atomic,
)


RULE = "bk-induced-path-v1"
CLUSTER_RULE = "last-contact-cluster-v1"
PAIR_LAYOUT = "pair-masses-v1"
CLIQUE_LAYOUT = "pair-cliques-v1"


def neighbourhood(nbr, v):
    o, x, y = v
    return {v} | {(b, x + dx, y + dy) for b, dx, dy in nbr[o]}


def entrance_types(family, rule=RULE):
    """All incoming directions modulo reflection fixing the root and height."""
    if rule not in (RULE, CLUSTER_RULE) or (rule == CLUSTER_RULE and family != "T"):
        raise ValueError("unsupported entrance rule")
    cell = honeycomb() if family == "H" else triangular_primitive()
    nbr = adjacency(cell)
    types = {}
    for o, incoming in enumerate(nbr):
        if family == "H" or rule == CLUSTER_RULE:
            choices = [(u,) for u in incoming]
        else:
            choices = [(u, v) for u, v in combinations(incoming, 2)
                       if v in neighbourhood(nbr, u)]
        for group in choices:
            key = (o, sum(u[2] for u in group))
            types.setdefault(key, []).append(frozenset(group))
    # H: (b,x,y) -> (b,-x-y-b+o,y); T: (x,y) -> (-x-y,y).
    for (o, _), groups in types.items():
        def reflect(v):
            b, x, y = v
            return b, -x-y-b+o, y
        for b, edges in enumerate(nbr):
            _, x, y = reflect((b, 0, 0))
            if set(map(reflect, edges)) != {(t, x+i, y+j) for t, i, j in edges}:
                raise ValueError("reflection does not preserve plane edges")
        group = groups[0]
        if set(groups) != {group, frozenset(map(reflect, group))}:
            raise ValueError("incoming directions are not reflection equivalent")
    return cell, dict(sorted(types.items()))


def row_spec(family, radius, bottom, top, p, q, factors, rule=RULE, pair_masses=False,
             cliques=False):
    if family not in ("H", "T") or not (radius >= 1 and bottom < 0 < top):
        raise ValueError("invalid family or aligned mask")
    cell, types = entrance_types(family, rule)
    if not (len(types) == len(factors) and all(f > 0 for f in factors)):
        raise ValueError(f"need positive weights in order {list(types)}")
    spec = dict(family=family, cell=cell, radius=radius, bottom=bottom, top=top,
                p=str(p), q=str(q), factors=list(map(str, factors)), rule=rule,
                version=CHECKPOINT_VERSION)
    if cliques and not pair_masses:
        raise ValueError("future cliques require pair masses")
    if pair_masses:
        spec["layout"] = CLIQUE_LAYOUT if cliques else PAIR_LAYOUT
    signature = hashlib.sha256(json.dumps(spec).encode("utf-8")).hexdigest()
    return cell, types, signature


def row_graph(cell, types, key, radius, bottom, top):
    root = (key[0], 0, 0)
    nbr = adjacency(cell)
    blocked = set.intersection(*(neighbourhood(nbr, u) for u in types[key][0]))
    blocked.remove(root)
    graph = aligned_graph(cell, radius, bottom, top, root, blocked)
    return root, blocked, graph


def cluster_selectors(vertices, edges, exits):
    """Yield (exterior site, selected parent, required closed site, next type)."""
    order = {u: i for i, u in enumerate(sweep_order(vertices, -2))}
    parents = defaultdict(list)
    for u, targets in exits.items():
        for z in targets:
            parents[z].append(u)
    neighbours = set(edges)
    for z, group in parents.items():
        if len(group) > 2 or (len(group) == 2 and tuple(sorted(group)) not in neighbours):
            raise ValueError("last contact needs singletons or adjacent pairs")
        group.sort(key=order.get)
        for i, u in enumerate(group):
            yield z, u, group[0] if i else None, (z[0], u[2]-z[2])


def cluster_weights(vertices, edges, exits, q, by_type, key):
    """Use the first *reached* parent of each exterior site in sweep order.

    Expose the root cluster in the mask. After the last contact with its
    boundary a path avoids the neighbourhood of every reached parent, so
    we may choose the parent after exploration. With two adjacent parents
    the second has priority precisely when it is reached and the first is
    closed. These two cases may now have different continuation weights.
    """
    weights, conditional = defaultdict(Fraction), defaultdict(list)
    for z, u, closed, target in cluster_selectors(vertices, edges, exits):
        weight = q**z[2] * by_type[target] / by_type[key]
        if closed is not None:
            conditional[u].append((closed, weight))
        else:
            weights[u] += weight
    return dict(weights), dict(conditional)


def path_lower_row(root, graph, p, q, by_type, key):
    """One explicit open path per selector gives a rational entry lower bound."""
    neighbours = defaultdict(list)
    for u, v in graph[1]:
        neighbours[u].append(v)
        neighbours[v].append(u)
    lower = dict.fromkeys(by_type, Fraction())
    for z, parent, closed, target in cluster_selectors(*graph):
        if root == closed:
            continue
        # A path for the second selector must avoid the first parent.
        # Its sites are independent of that parent's required closure.
        distance = {root: 0}
        queue = [root]
        for u in queue:
            if u == parent:
                probability = p**(distance[u] + 1)
                if closed is not None:
                    probability *= 1-p
                lower[target] += probability * q**z[2] * by_type[target] / by_type[key]
                break
            for v in neighbours[u]:
                if v != closed and v not in distance:
                    distance[v] = distance[u] + 1
                    queue.append(v)
    return list(lower.values())


def two_step_bounds(rows, lower):
    """For K >= L and K 1 <= R, bound K² 1 by max(R) R - L(max(R) 1 - R)."""
    largest = max(rows)
    if (len(rows) != len(lower) or any(len(row) != len(rows) for row in lower)
            or any(min(row) < 0 or sum(row) > r for r, row in zip(rows, lower))):
        raise ValueError("inconsistent lower transition matrix")
    return [largest*r - sum(x*(largest-y) for x, y in zip(row, rows))
            for r, row in zip(rows, lower)]


def row_sum(cell, types, key, factors, mask, p, q, max_states, backend, checkpoint,
            rule=RULE, pair_masses=False, cliques=False, resume_sweep=None):
    root, blocked, (vertices, edges, exits) = row_graph(cell, types, key, *mask)
    by_type = dict(zip(types, factors))
    coordinate = -1 if cell == triangular_primitive() else 2

    def multiplier(z, parents):
        # For a singleton T parent either adjacent pair containing it is
        # admissible: intersecting more neighbourhoods weakens the restriction.
        o, x, y = z
        directions = {(b, i-x, j-y) for b, i, j in parents}
        candidates = [by_type[k] for k, groups in types.items()
                      if k[0] == o and any(directions <= g for g in groups)]
        if not candidates:
            raise ValueError(f"uncovered entrance at {z}: {directions}")
        return min(candidates) / by_type[key]

    if rule == CLUSTER_RULE:
        coordinate = -2
        weights, conditional = cluster_weights(vertices, edges, exits, q, by_type, key)
    else:
        weights, conditional = grouped_weights(
            vertices, edges, exits, q, coordinate, multiplier)
    bound, peak = connection_sum(
        vertices, edges, weights, p, upper=True, max_states=max_states,
        coordinate=coordinate, backend=backend, root=root,
        conditional=conditional, checkpoint_path=checkpoint, pair_masses=pair_masses,
        cliques=cliques, resume_sweep=resume_sweep)
    return dict(entrance=list(key), root_vertex=list(root),
                forbidden=[list(v) for v in sorted(blocked)],
                weight_upper_num=bound, vertices=len(vertices), edges=len(edges),
                paired_exits=sum(map(len, conditional.values())), peak=peak)


def certify(family, mask, p, q, factors, max_states, backend=None, out=None, *, rule=RULE,
            pair_masses=False, cliques=False, resume_from=None, resume_digests=None):
    radius, bottom, top = mask
    p, q = Fraction(p), Fraction(q)
    factors = list(map(Fraction, factors))
    if not (0 < p < 1 and q > 1 and max_states > 0):
        raise ValueError("invalid probability, tilt or state cap")
    if pair_masses and (not backend or backend == "numba"):
        raise ValueError("pair masses require a compiled C++ backend")
    cell, types, signature = row_spec(family, *mask, p, q, factors, rule, pair_masses, cliques)
    scale = 3 if family == "T" else 1
    suffix = "cluster" if rule == CLUSTER_RULE else "induced"
    key = f"{p} exit {radius} {bottom} {top} {q} {suffix}"
    record = dict(checkpoint_version=CHECKPOINT_VERSION, exit_rule=rule,
                  calculation_id=signature, scale=SCALE, p=str(p), q=str(q),
                  max_states=max_states, rate_scale=scale,
                  rate_exact=f"{scale}*log({q})", rate_candidate=scale*math.log(float(q)),
                  frontier_pruning="none", backend_protocol=4 if family == "T" else 3,
                  backend="cpp" if backend else "python", complete=False, verified=False,
                  mask=dict(type="aligned", radius=radius, bottom=bottom, top=top),
                  factors=list(map(str, factors)), rows=[])
    if pair_masses:
        record.update(layout=CLIQUE_LAYOUT if cliques else PAIR_LAYOUT,
                      peak_units="allocated mass slots")
    data = dict(method=METHOD, family=family, results={key: record})
    previous = {}
    seed = None
    if resume_digests and not resume_from:
        raise ValueError("missing source for pair restart digests")
    if resume_from is not None:
        if not out or not pair_masses or resume_from.resolve() == out.resolve():
            raise ValueError("import requires pair masses and a separate output")
        raw = resume_from.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if resume_digests and digest != resume_digests[0]:
            raise ValueError("pair restart prefix digest mismatch")
        src = json.loads(raw)
        prior = src.get("results", {}).get(key, {})
        if (src.get("method") != METHOD or src.get("family") != family
                or list(src.get("results", {})) != [key]
                or any(prior.get(k) != v for k, v in record.items()
                       if k not in ("max_states", "rows"))
                or type(prior.get("max_states")) is not int or not 0 < prior["max_states"] <= max_states):
            raise ValueError("incompatible source for pair restart")
        validate_rows(family, prior, partial=True)
        prefix = prior["rows"]
        previous = {tuple(r["entrance"]): r for r in prefix}
        folder = resume_from.with_name(resume_from.name + ".checkpoints")
        seed = (folder / f"{signature[:24]}.row{len(prefix)}.json", prior["max_states"],
                resume_digests[1] if resume_digests else None)
        print("importing", len(prefix), "complete rows", digest, flush=True)
    if out and out.exists():
        old = json.loads(out.read_bytes())
        if (old.get("method") != METHOD or old.get("family") != family
                or list(old.get("results", {})) != [key]
                or old["results"][key].get("calculation_id") != signature):
            raise ValueError("different calculation; use a new --out")
        saved_rows = old["results"][key]["rows"]
        if resume_from is not None and saved_rows[:len(prefix)] != prefix:
            raise ValueError("restart prefix differs from destination")
        previous = {tuple(row["entrance"]): row for row in saved_rows}

    def reusable(row, entrance):
        return (isinstance(row, dict) and row.get("calculation_id") == signature
                and row.get("entrance") == list(entrance)
                and row.get("root_vertex") == [entrance[0], 0, 0]
                and type(row.get("weight_upper_num")) is int
                and row["weight_upper_num"] > 0)

    directory = out.with_name(out.name + ".checkpoints") if out else None
    for i, entrance in enumerate(types):
        checkpoint = directory / f"{signature[:24]}.row{i}.json" if out else None
        row = previous.get(entrance)
        if not reusable(row, entrance) and checkpoint and checkpoint.is_file():
            try:
                row = json.loads(checkpoint.read_bytes())
            except (OSError, ValueError):
                row = None
        if not reusable(row, entrance):
            stop = os.environ.get("RMQ_STOP_FILE")
            if stop and Path(stop).exists():
                raise Preempted
            row = row_sum(cell, types, entrance, factors, mask, p, q,
                          max_states, backend, checkpoint, rule, pair_masses, cliques,
                          resume_sweep=seed if seed and i == len(prefix) else None)
            row["calculation_id"] = signature
            if checkpoint:
                write_json_atomic(checkpoint, row)
        record["rows"].append(row)
        if out and len(record["rows"]) > len(previous):
            write_json_atomic(out, data)
            print(f"{i+1}/{len(types)}", entrance, row["weight_upper_num"]/SCALE,
                  "peak", row["peak"], flush=True)

    record["orbits"] = []
    for o in range(cell[0]):
        rows = [r for r in record["rows"] if r["entrance"][0] == o]
        record["orbits"].append(dict(
            checkpoint_version=CHECKPOINT_VERSION, calculation_id=signature,
            root_orbit=o, root_vertex=[o, 0, 0], peak=max(r["peak"] for r in rows),
            weight_upper_num=max(r["weight_upper_num"] for r in rows)))
    record["complete"] = True
    record["verified"] = all(r["weight_upper_num"] < SCALE for r in record["rows"])
    if out:
        write_json_atomic(out, data)
    return data


def validate_rows(family, record, *, two_step=False, rows_only=False, partial=False):
    mask = record["mask"]
    spec = mask["radius"], mask["bottom"], mask["top"]
    factors = list(map(Fraction, record["factors"]))
    rule = record["exit_rule"]
    if two_step and rule != CLUSTER_RULE:
        raise ValueError("two-step check requires last-contact rows")
    if "layout" in record and (record["layout"] not in (PAIR_LAYOUT, CLIQUE_LAYOUT)
                               or record.get("peak_units") != "allocated mass slots"
                               or record.get("backend") != "cpp"):
        raise ValueError("invalid entrance transfer layout")
    cell, types, signature = row_spec(family, *spec, record["p"], record["q"], factors,
                                     rule, "layout" in record, record.get("layout") == CLIQUE_LAYOUT)
    count = len(record.get("rows", ()))
    if partial and (two_step or rows_only or record.get("complete") is not False
                    or record.get("verified") is not False or "orbits" in record):
        raise ValueError("expected an incomplete prefix")
    if (record.get("calculation_id") != signature or mask["type"] != "aligned"
            or not (0 < count <= len(types) if partial else count == len(types))
            or type(record.get("max_states")) is not int or record["max_states"] < 1
            or record.get("backend_protocol") != (4 if family == "T" else 3)):
        raise ValueError("incomplete or incompatible induced-path certificate")
    maxima = {}
    lower = []
    for k, row in zip(types, record["rows"]):
        root, blocked, (vertices, edges, exits) = row_graph(cell, types, k, *spec)
        if rule == CLUSTER_RULE:
            _, selectors = cluster_weights(vertices, edges, exits, Fraction(record["q"]),
                                           dict(zip(types, factors)), k)
            if row.get("paired_exits") != sum(map(len, selectors.values())):
                raise ValueError("incorrect last-contact selector count")
        if (row.get("entrance") != list(k) or row.get("calculation_id") != signature
                or row.get("root_vertex") != list(root)
                or row.get("forbidden") != [list(v) for v in sorted(blocked)]
                or row.get("vertices") != len(vertices) or row.get("edges") != len(edges)
                or type(row.get("peak")) is not int or not 1 <= row["peak"] <= record["max_states"]
                or type(row.get("weight_upper_num")) is not int
                or row["weight_upper_num"] <= 0
                or (not (two_step or rows_only or partial) and row["weight_upper_num"] >= SCALE)):
            raise ValueError("invalid or unverified induced-path row")
        maxima[k[0]] = max(maxima.get(k[0], 0), row["weight_upper_num"])
        if two_step:
            lower.append(path_lower_row(root, (vertices, edges, exits),
                                        Fraction(record["p"]), Fraction(record["q"]),
                                        dict(zip(types, factors)), k))
    if partial:
        return
    if maxima != {r["root_orbit"]: r["weight_upper_num"] for r in record["orbits"]}:
        raise ValueError("incorrect induced-path orbit maximum")
    for orbit in record["orbits"]:
        peak = max(r["peak"] for r in record["rows"] if r["entrance"][0] == orbit["root_orbit"])
        if orbit.get("peak") != peak:
            raise ValueError("incorrect entrance state count")
    if two_step or rows_only:
        rows = [Fraction(r["weight_upper_num"], SCALE) for r in record["rows"]]
        if record.get("verified") is not (max(rows) < 1):
            raise ValueError("incorrect one-step verification flag")
        if rows_only:
            return rows
        bounds = two_step_bounds(rows, lower)
        if max(bounds) >= 1:
            raise ValueError("inconclusive two-step contraction")
        return dict(one_step_verified=record["verified"], two_step_verified=True,
                    types=list(map(list, types)), one_step_upper=list(map(str, rows)),
                    lower_matrix=[list(map(str, row)) for row in lower],
                    two_step_upper=list(map(str, bounds)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=("H", "T"))
    parser.add_argument("--exit", dest="mask", type=int, nargs=3, required=True)
    parser.add_argument("--p", type=Fraction, required=True)
    parser.add_argument("--q", type=Fraction, required=True)
    parser.add_argument("--factors", type=Fraction, nargs="+",
                        help="T: -3,0,3; T --last-contact: -2,-1,1,2; H: (0,-1),(0,0),(1,0),(1,1)")
    parser.add_argument("--last-contact", action="store_true",
                        help="T only: expose the local cluster and use one reached parent")
    parser.add_argument("--max-states", type=int, default=1_000_000)
    parser.add_argument("--backend", type=Path)
    parser.add_argument("--pair-masses", action="store_true",
                        help="share partitions across tag placements (cap counts mass slots)")
    parser.add_argument("--cliques", action="store_true",
                        help="with --pair-masses, identify equivalent singleton histories")
    parser.add_argument("--resume-from", type=Path,
                        help="import matching partial pair rows and the next sweep under a raised cap")
    parser.add_argument("--resume-digests", nargs=2, metavar=("PREFIX_SHA256", "SWEEP_SHA256"),
                        help="require these hashes when importing the prefix and sweep")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.last_contact and args.family != "T":
        parser.error("--last-contact requires T")
    if args.cliques and not args.pair_masses:
        parser.error("--cliques requires --pair-masses")
    rule = CLUSTER_RULE if args.last_contact else RULE
    factors = args.factors or [Fraction(1)] * len(entrance_types(args.family, rule)[1])
    result = certify(args.family, args.mask, args.p, args.q, factors,
                     args.max_states, args.backend, args.out, rule=rule,
                     pair_masses=args.pair_masses, cliques=args.cliques, resume_from=args.resume_from,
                     resume_digests=args.resume_digests)
    print("verified", next(iter(result["results"].values()))["verified"])


if __name__ == "__main__":
    main()
