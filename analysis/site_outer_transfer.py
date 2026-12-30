"""Reprice an H sweep using the two sums of the exterior comparison.

The original contraction supplies the weaker exponential bound. No new
occupation is used. Each sum has to be dominated separately, including at
originally free selectors. The offer itself contains no measured row bounds.
"""
import argparse
import json
import os
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

import site_inner_strip as inner
import site_outer_bound as outer
import site_outer_crosscheck as check
import site_outer_joint as joint
import site_outer_remainder as remainder
import site_priced_exit as direct
import site_rim_bound as rim
import site_rim_direct as extended
from site_exit_tubes import plan as tube_spec
from site_induced_exit import entrance_types, row_graph
from site_priced_exit import require
from site_strip_certify import SCALE, write_json_atomic

METHOD = "site-honeycomb-exterior-prices-v1"


def geometry(plan, old):
    """Regenerate the four masks. Zero dummy masses request coefficients only."""
    if not __debug__:
        raise RuntimeError("enable assertions for the independent H check")
    require(plan["family"] == "H" and plan["method"] in (direct.PLAN, extended.PLAN),
            "expected an H pricing plan")
    mask, p, a = plan["mask"], Q(plan["p"]), Q(plan["tilt"])
    rec = direct.parameters("H", mask, p, a, list(map(Q, plan["weights"])))
    rec.update(rows=[], scale=SCALE)
    shell, tasks = tube_spec("H", mask, p, 1, 1)
    items = [{"entrance": list(key), "site": list(z), "parent": list(u),
              "closed": None, "target": list(t), "num": 0, "peak": 0} for key, z, u, _, t, _ in tasks]
    shell.update(complete=True, selectors=items)
    kernel, laws, links = direct.support(rec, shell, [Q()]*4)
    cell, types = entrance_types("H")
    sets, roots = [], []
    for i, (key, row, bridge) in enumerate(zip(types, old, links["bridges"], strict=True)):
        root, forbidden, graph = row_graph(cell, types, key, *mask)
        group = [it for it in items if it["entrance"] == list(key)]
        require(root == row[0] and graph == row[1] and row[2] == [
            (tuple(it["site"]), tuple(it["parent"]), None, tuple(it["target"])) for it in group],
            "different H selector order")
        rec["rows"].append({"entrance": list(key), "root_vertex": list(root), "forbidden": list(forbidden),
                            "vertices": len(graph[0]), "edges": len(graph[1]), "paired_exits": 0})
        inside = set(graph[0])
        rim.check_faces(inside, root, bridge)
        inner.check_geometry(inside, root, bridge)
        outer.check_components(bridge, group, inside)
        rel = (*laws[i].relations, *rim.neighbours_of_parent(bridge, group, root))
        laws[i] = laws[i]._replace(relations=rel)
        sets.append(group)
        roots.append(root)
    return rec, shell, kernel, laws, links["bridges"], sets, roots


def model(data, tilt):
    rec, _, kernel, laws, bridges, groups, roots = data
    require(tilt > Q(rec["q"]), "need a stronger H tilt")
    return outer.model(kernel, laws, bridges, groups, roots, Q(rec["p"]), tilt,
                       list(map(Q, rec["factors"])), pairs=True)


def replay(data, offer):
    """Rebuild the absolute prices by enumerating the exterior bits."""
    rec, shell, _, _, bridges, _, _ = data
    w = dict(offer, exterior_rule=outer.RULE, grid=rim.GRID, envelope_rule="per-contact-v1",
             payment_rule=outer.PAIRS, interior_rule=inner.RULE,
             pair_fees=[[list(v) for v in pair] for pair in outer.pair_fees()],
             ratio=str(Q(offer["tilt"])/Q(rec["q"])))
    move = {"selector_witness": w, "bridges": bridges, "exit_occupation": rec["p"]}
    return check.h_rows(rec, shell, move, rec["q"], direct=True)


def reconstruct(plan, old, offer, *, data=None):
    """Check every price using both arithmetic implementations, without an LP."""
    if data is None:
        data = geometry(plan, old)
    rec, _, kernel, laws, _, _, _ = data
    p, anchor, tilt = Q(rec["p"]), Q(rec["q"]), Q(offer["tilt"])
    require(set(offer)-{"lower_h"} == {"method", "family", "mask", "p", "anchor", "tilt", "tables",
                                       "multiplier", "parent_dual", "envelope"}
            and offer["method"] == METHOD and offer["family"] == plan["family"] == "H"
            and offer["mask"] == plan["mask"] and Q(offer["p"]) == p == Q(plan["p"])
            and Q(offer["anchor"]) == anchor == Q(plan["tilt"]) and 1 < anchor < tilt,
            "invalid H exterior transfer")
    rates, groups = model(data, tilt)
    tables = offer["tables"]
    for name in rates:
        kind, j = map(int, name.split(":")[:2])
        outer.check_prices(kind, p, tables[name], True, j if name.endswith(":pair") else 0)
    charges = outer.evaluate(kernel, laws, [Q()]*4, p, anchor, tilt, anchor, rates, groups, tables,
                             offer["multiplier"], offer["parent_dual"], offer["envelope"],
                             inner_five=True, direct=True)
    require(tuple(charges) == replay(data, offer), "independent H prices disagree")
    return charges


def factors(old, charges):
    """Take a separate maximum over selectors for each exponential weight."""
    strong, weak = charges
    require(len(old) == len(strong) == len(weak) == 4, "missing H price row")
    answer = []
    for (_, _, entries, paid), first, second in zip(old, strong, weak, strict=True):
        require(len(entries) == len(paid) and max(paid) > 0, "invalid H price row")
        ratios = []
        for values in (first, second):
            pairs = list(zip(paid, values, strict=True))
            require(all(c >= 0 and d >= 0 and (c or not d) for c, d in pairs),
                    "uncovered H selector")
            ratios.append(max(d/c for c, d in pairs if c))
        answer.append(tuple(ratios))
    return answer


def compare(plan, old, offer, upper):
    prices = reconstruct(plan, old, offer)
    ratios = factors(old, prices)
    if "lower_h" in offer:
        lower = remainder.lower_masses(plan, old, offer["lower_h"])
        return remainder.compare(old, prices, lower, upper, ratios)
    rows = []
    for (strong, weak), limit in zip(ratios, upper, strict=True):
        require(0 < limit < 1, "no initial H contraction")
        rows.append({"raw_upper": str(limit), "factor": str(strong), "anchor_factor": str(weak),
                     "upper": str(limit*max(strong, weak))})
    return rows


def propose(plan, old, data, tilt, limits, tables, cuts, checkpoint=None, *, lower_h=None):
    """Choose prices for hypothetical budgets; no upper bound is asserted."""
    require(len(limits) == 4 and 0 < min(limits) <= max(limits) <= 1, "bad planning budgets")
    if lower_h is not None:
        lower = remainder.lower_masses(plan, old, lower_h)
        data, limits = remainder.residual_kernel(data, old, lower, limits)
    rec, _, kernel, laws, _, _, _ = data
    p, anchor = Q(rec["p"]), Q(rec["q"])
    guess = plan["multiplier"]
    rates, groups = model(data, tilt)
    for name, steps in rates.items():
        if name not in tables:
            kind, j = map(int, name.split(":")[:2])
            role = j if name.endswith(":pair") else 0
            objective = [v*guess[k]/guess[j] for k, v in steps]
            tables[name] = outer.prices(kind, p, objective, True, role)
            if checkpoint:
                checkpoint(tables)
    # Treat tiny prices as zero during the floating search. This prevents
    # an absolute feasibility tolerance from becoming a large relative error.
    paid = [[c if c >= b/10000 else Q() for c, b in zip(row[3], law.base, strict=True)]
            for row, law in zip(old, laws, strict=True)]
    x, dual, coeff = joint.propose(kernel, laws, limits, p, anchor, tilt, anchor, rates, groups,
                                   tables, guess, cuts, paid=paid, inner_five=True)
    offer = {"method": METHOD, "family": "H", "mask": plan["mask"], "p": str(p), "anchor": str(anchor),
             "tilt": str(tilt), "multiplier": x, "parent_dual": dual, "envelope": coeff, "tables": tables}
    if lower_h is not None:
        offer["lower_h"] = lower_h
    return offer


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("plan", type=Path)
    cmd = ap.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--check", type=Path)
    cmd.add_argument("--out", type=Path)
    ap.add_argument("--tilt", type=Q)
    ap.add_argument("--budget", type=Q, nargs=4, help="hypothetical upper costs, for search only")
    ap.add_argument("--lower-h", type=Path, help="subtract H tube reaches in a contained mask at equal or higher p")
    ap.add_argument("--seed-tables", type=Path, help="start from a previous offer's tables; all are rechecked")
    args = ap.parse_args()
    if args.check and (args.budget or args.tilt is not None or args.lower_h or args.seed_tables) or (
            args.out and args.tilt is None):
        ap.error("use --tilt and optional planning inputs only with --out")
    raw = args.plan.read_bytes()
    plan = json.loads(raw)
    old = (extended if plan["method"] == extended.PLAN else direct).reconstruct(plan)
    data = geometry(plan, old)
    if args.check:
        offer = json.loads(args.check.read_bytes())
    else:
        budgets = args.budget or [Q(1)]*4
        lower_h = remainder.reference(args.lower_h) if args.lower_h else None
        seed = args.seed_tables.read_bytes() if args.seed_tables else b""
        signature = sha256(raw+seed+str((args.tilt, budgets, lower_h)).encode()+Path(__file__).read_bytes()
                           +Path(remainder.__file__).read_bytes()+Path(joint.__file__).read_bytes()).hexdigest()
        work = args.out.with_suffix(".work")/signature[:24]
        cache, stage = work/"tables.json", work/"proposal.json"

        def persist(path, value):
            write_json_atomic(path, value)
            if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                raise InterruptedError("stopped after H price checkpoint")

        if stage.is_file():
            offer = json.loads(stage.read_bytes())
        else:
            tables = json.loads(cache.read_bytes()) if cache.is_file() else json.loads(seed)["tables"] if seed else {}
            offer = propose(plan, old, data, args.tilt, budgets, tables, {}, lambda t: persist(cache, t),
                            lower_h=lower_h)
            persist(stage, offer)
        require(Q(offer["tilt"]) == args.tilt and offer.get("lower_h") == lower_h, "different H planning inputs")
    costs = reconstruct(plan, old, offer, data=data)
    ratios = factors(old, costs)
    if "lower_h" in offer:
        lower = remainder.lower_masses(plan, old, offer["lower_h"])
        print("H reaches used", [sum(v > 0 for v in row) for row in lower])
        if args.out and max(budgets) < 1:
            rows = remainder.compare(old, costs, lower, budgets, ratios)
            print("hypothetical H costs only", [float(Q(r["upper"])) for r in rows])
    if args.out:
        direct.save(args.out, offer)
    print("H proposal only", offer["tilt"], "strong, weak factors", [tuple(map(float, r)) for r in ratios])
    print("SHA256", sha256((args.out or args.check).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
