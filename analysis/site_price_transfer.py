"""Change the tilt of a directly priced exit sweep by comparing each charge.

An offer is a proposed price plan, not a certificate. The paired check
regenerates both sets of rational charges, including the independent
reconstruction, and checks both original sweeps before using the offer.
"""
import argparse
import json
import warnings
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

from site_crossover_certificate import reciprocal_log_bound
from site_exit_tubes import plan as tube_spec
from site_parent_relations import forms, inequality
from site_priced_exit import (
    PLAN,
    checked,
    combine,
    parameters,
    reconstruct,
    require,
    save,
    support,
)

METHOD = "site-priced-transfer-v1"
BRACKET = "site-priced-bracket-v1"
HEIGHT = "site-honeycomb-uniform-height-v1"
GRID = 10**13


def domination(old, new, upper):
    """An entry with zero old charge must still have zero clipped charge."""
    bounds = []
    for a, b, limit in zip(old, new, upper, strict=True):
        require(a[0] == b[0] and a[2] == b[2] and len(a[2]) == len(a[3]) == len(b[3]),
                "different selector order")
        pairs = list(zip(a[3], b[3], strict=True))
        require(0 < limit < 1 and all(x >= 0 and y >= 0 and (x or not y) for x, y in pairs),
                "uncovered selector or unverified row")
        require(any(x for x, _ in pairs), "empty row of prices")
        ratio = max(Q(y, x) for x, y in pairs if x)
        require(ratio > 0 and all(y <= ratio*x for x, y in pairs), "bad price ratio")
        bounds.append({"raw_upper": str(limit), "factor": str(ratio), "upper": str(limit*ratio)})
    require(len(bounds) == 4, "missing entrance")
    return bounds


def compare(plan, offer, upper, *, original=None):
    import site_outer_transfer as exterior
    from site_rim_direct import PLAN as RIM
    from site_rim_direct import reconstruct as rim_reconstruct
    from site_triangle_transfer import METHOD as LATE
    from site_triangle_transfer import reconstruct as late_reconstruct

    require(plan["family"] == offer["family"] and plan["mask"] == offer["mask"]
            and Q(plan["p"]) == Q(offer["p"]) and Q(offer["tilt"]) >= Q(plan["tilt"]),
            "the selector probabilities must stay fixed")
    if original is None:
        original = (rim_reconstruct if plan["method"] == RIM else reconstruct)(plan)
    if offer["method"] == LATE:
        return domination(original, late_reconstruct(plan, original, offer), upper)
    if offer["method"] == exterior.METHOD:
        return exterior.compare(plan, original, offer, upper)
    if offer["method"] == HEIGHT:
        require(offer == height_offer(plan, Q(offer["tilt"])), "different height lift")
        # A common increase in the old normalization covers every possible
        # resource, including the two additional steps beyond a contact.
        extra = (Q(offer["tilt"])/Q(plan["tilt"]))**offer["height"]
        rows = []
        for root, graph, entries, prices in original:
            require(max(z[2] for z, *_ in entries)+2 <= offer["height"], "insufficient H height")
            rows.append((root, graph, entries, [v*extra for v in prices]))
        return domination(original, rows, upper)
    if plan["method"] == RIM:
        require(offer == plan, "unknown direct rim transfer")
        return domination(original, original, upper)
    return domination(original, reconstruct(offer), upper)


def height_offer(plan, tilt):
    """Use one height cap for the original H continuations and both step bounds."""
    from site_rim_direct import PLAN as RIM
    require(plan["family"] == "H" and plan["method"] in (PLAN, RIM) and tilt >= Q(plan["tilt"]),
            "expected a fixed honeycomb comparison")
    return {"method": HEIGHT, "family": "H", "mask": plan["mask"], "p": plan["p"],
            "anchor": plan["tilt"], "tilt": str(tilt), "height": plan["mask"][2]+3}


def search_data(plan):
    """Only geometry is needed. Fill the selector probabilities with zeroes."""
    f, p, q = plan["family"], Q(plan["p"]), Q(plan["tilt"])
    record = parameters(f, plan["mask"], p, q, list(map(Q, plan["weights"])))
    spec, tasks = tube_spec(f, plan["mask"], p, 1, 1)
    spec.update(complete=True, selectors=[
        {"entrance": list(key), "site": list(z), "parent": list(u), "target": list(t),
         "closed": list(c) if c is not None else None, "num": 0, "peak": 0}
        for key, z, u, c, t, _ in tasks])
    kernel, parents, _ = support(record, spec, [Q()]*4)
    return kernel, parents


def propose(plan, original, upper, tilt, data):
    """Maximise common slack in the coefficient inequalities, in old base units."""
    import numpy as np
    from scipy.optimize import OptimizeWarning, linprog
    from scipy.sparse import coo_matrix

    kernel, parents = data
    p, q = Q(plan["p"]), Q(plan["tilt"])
    require(tilt > q, "need a larger tilt")
    terms = [forms(row, law, tilt/q, tilt, p)
             for row, law in zip(kernel, parents, strict=True)]
    guess = plan["multiplier"]

    def cost(option):
        return sum(v*guess[j] for j, v in option)

    # The first four columns are entrance multipliers, followed by the
    # common slack. All remaining columns have nonnegative lower bounds.
    columns, constraints = 5, 0
    triplets, indices = [], []
    for i, (law, (pieces, _, switches), row, limit) in enumerate(
            zip(parents, terms, original, upper, strict=True)):
        offset = constraints
        for choices, base, old in zip(pieces, law.base, row[3], strict=True):
            for options in choices:
                triplets.extend((constraints, j, float(v)) for j, v in min(options, key=cost))
            triplets.append((constraints, i, -float(old/(base*limit))))
            # A small strict reserve on clipped zeroes protects against
            # rounding of the proposed multipliers. Verification needs none.
            triplets.append((constraints, 4, float(old/base) if old else 0.001))
            constraints += 1
        positions = {k: columns+j for j, k in enumerate((*law.relations, *switches))}
        indices.append(positions)
        columns += len(positions)
        for key, col in positions.items():
            if key in switches:
                rule = switches[key]
                cap = max(rule.ceilings, key=cost)
                triplets.append((constraints, col, 1.))
                triplets.extend((constraints, j, -float(v)) for j, v in cap)
                if rule.extra is not None:
                    triplets.append((constraints, positions[rule.extra], -1.))
                constraints += 1
                shifts = rule.shift
            else:
                shifts = inequality(key, p)
            triplets.extend((offset+k, col, float(v/law.base[k])) for k, v in shifts)
    ii, jj, vv = zip(*triplets, strict=True)
    matrix = coo_matrix((vv, (ii, jj)), shape=(constraints, columns)).tocsr()
    norm = np.zeros((1, columns))
    norm[0, :4] = 1.
    objective = np.zeros(columns)
    objective[4] = -1.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*threads.*")
        result = linprog(objective, matrix, np.zeros(constraints), A_eq=norm, b_eq=[4.],
                         bounds=[(.01, None)]*4+[(None, None)]+[(0, None)]*(columns-5),
                         options={"threads": 1}, method="highs")
    if not result.success or result.x[4] <= 0:
        return None
    values = [round(v*GRID) for v in result.x.tolist()]
    x, duals = values[:4], []
    for positions, (_, _, switches) in zip(indices, terms, strict=True):
        amounts = {}
        for key, col in positions.items():
            value = values[col]
            if key in switches:
                value = min(value, switches[key].limit(x, amounts))
            if value > 0:
                amounts[key] = value
        duals.append([[*key, value] for key, value in amounts.items()])
    return dict(plan, tilt=str(tilt), multiplier=x, parent_dual=duals)


def offer_for(plan_path, report, grid, *, late=False, height=False):
    """A single completed run suffices for planning. No plane claim is made here."""
    import site_rim_direct as rim
    import site_triangle_transfer as triangle

    plan = json.loads(plan_path.read_bytes())
    require(not (height and late), "choose one repricing rule")
    if plan["method"] == rim.PLAN:
        require(height, "the direct rim plan needs the H height rule")
        original = rim.reconstruct(plan)
        record = rim.checked(plan_path, report, jobs=original)
    else:
        record = checked(plan_path, report)
        original = reconstruct(plan)
    require(record["verified"] and record["engine"] in ("integer", "pair"), "no priced contraction")
    upper = [Q(row["upper_num"], record["scale"]) for row in record["rows"]]
    if late:
        data = triangle.geometry(plan, original)
    elif not height:
        data = search_data(plan)
    for tilt in sorted(set(grid), reverse=True):
        if height:
            offer = height_offer(plan, tilt)
        else:
            search = triangle.propose if late else propose
            offer = search(plan, original, upper, tilt, data)
        if offer is None:
            continue
        if late:
            proposed = triangle.reconstruct(plan, original, offer, data=data)
            if any(not a and b for old, new in zip(original, proposed, strict=True)
                   for a, b in zip(old[3], new[3], strict=True)):
                continue
            rows = domination(original, proposed, upper)
        else:
            rows = compare(plan, offer, upper, original=original)
        maximum = max(Q(r["upper"]) for r in rows)
        if maximum < 1:
            print("proposal only", plan["family"], tilt, "largest comparison", float(maximum))
            return offer
    raise ValueError("no improving offer on the supplied grid")


def certify(groups):
    """Require the two complementary plans and independent sweeps of both."""
    import site_rim_direct as rim

    direct_rim = any(json.loads(g[0].read_bytes())["method"] == rim.PLAN for g in groups)
    source = (rim.combine if direct_rim else combine)([g[:3] for g in groups])
    pairs, rates = {}, []
    for plan_path, a, b, offer_path in groups:
        payloads = [p.read_bytes() for p in (plan_path, a, b, offer_path)]
        plan, first, second, trial = map(json.loads, payloads)
        f = plan["family"]
        old = source["pairs"][f]
        digests = [sha256(raw).hexdigest() for raw in payloads]
        require(old["sources"] == {p.as_posix(): digest for p, digest in
                                  zip((plan_path, a, b), digests[:3], strict=True)},
                "sweep changed after verification")
        # combine already checked both hash chains and that the integer
        # bounds are no larger. Use the larger, primary upper bounds.
        inputs = {v["engine"]: v for v in (first, second)}
        primary = inputs["pair"]
        upper = [Q(row["upper_num"], primary["scale"]) for row in primary["rows"]]
        rows = compare(plan, trial, upper)
        require(all(Q(r["upper"]) < 1 for r in rows), "new price comparison does not contract")
        rate = Q(trial["tilt"])**(3 if f == "T" else 1)
        rates.append(rate)
        paths = [plan_path, a, b, offer_path]
        pairs[f] = {"paths": [p.as_posix() for p in paths], "occupation": old["occupation"],
                    "exp_rate": str(rate), "sha256": digests, "rows": rows}
    bound = min(rates)
    require(bound > min(Q(s["exp_rate"]) for s in source["pairs"].values()), "no common gain")
    return {"method": METHOD, "verified": True, "original": source, "pairs": pairs,
            "upper_exact": f"1/log({bound})", "upper": reciprocal_log_bound(bound, lower=False)}


def verify(record):
    groups = [[Path(s) for s in record["pairs"][f]["paths"]] for f in ("H", "T")]
    require(record == certify(groups), "different price comparison")
    return groups


def verify_upper(record):
    """Recover a direct or transferred upper bound without relying on JSON key order."""
    if record["method"] == METHOD:
        return verify(record)
    plans = {"H": PLAN, "T": PLAN}
    compute = combine
    if record["method"] == "site-direct-rim-upper-v1":
        import site_rim_direct
        plans["H"] = site_rim_direct.PLAN
        compute = site_rim_direct.combine
    else:
        require(record["method"] == "site-priced-upper-v1", "wrong priced upper method")
    groups = []
    for f in ("H", "T"):
        files = {}
        for name, digest in record["pairs"][f]["sources"].items():
            path = Path(name)
            raw = path.read_bytes()
            require(sha256(raw).hexdigest() == digest, "different pricing source")
            data = json.loads(raw)
            role = "plan" if data["method"] == plans[f] else data.get("engine")
            require(data["family"] == f and role not in files, "wrong sweep family or role")
            files[role] = path
        require(set(files) == {"plan", "pair", "integer"}, "incomplete price sources")
        groups.append([files[k] for k in ("plan", "pair", "integer")])
    require(record == compute(groups), "different priced upper bound")
    return groups


def join(parent, upper, *, saved=None):
    """Keep both strict signs and the lower endpoint from a checked cover bracket."""
    from site_certificate_crosscheck import main as check_parent
    check_parent(parent)
    raw = parent.read_bytes()
    doc = json.loads(raw)
    require(doc["method"] == "site-plane-crossover-cover-v1" and doc["verified"] is True,
            "wrong cover bracket")
    groups = verify_upper(upper)
    limits = doc["a_star"]
    require(Q(limits["lower"]) < Q(upper["upper"]) < Q(limits["upper"]), "no strict improvement")
    result = {"method": BRACKET, "verified": True, "certificate": parent.as_posix(),
              "certificate_sha256": sha256(raw).hexdigest(), "p_star": doc["p_star"],
              "a_star": {"lower": limits["lower"], "upper": upper["upper"], "upper_exact": upper["upper_exact"]},
              "pricing": upper}
    require(saved is None or saved == result, "different priced bracket")
    return result, groups


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    cmd = ap.add_subparsers(dest="task", required=True)
    a = cmd.add_parser("offer")
    a.add_argument("plan", type=Path)
    a.add_argument("report", type=Path)
    a.add_argument("tilt", type=Q, nargs="+")
    rule = a.add_mutually_exclusive_group()
    rule.add_argument("--late-t", action="store_true", help="reprice after the T height surcharge")
    rule.add_argument("--height-h", action="store_true", help="lift all H prices by the same factor")
    a.add_argument("--out", type=Path, required=True)
    b = cmd.add_parser("combine")
    b.add_argument("--pair", type=Path, action="append", nargs=4, required=True,
                   metavar=("PLAN", "PRODUCER", "REPLAY", "OFFER"))
    b.add_argument("--out", type=Path, required=True)
    c = cmd.add_parser("check")
    c.add_argument("path", type=Path)
    j = cmd.add_parser("join")
    j.add_argument("parent", type=Path)
    j.add_argument("upper", type=Path)
    j.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.task == "offer":
        save(args.out, offer_for(args.plan, args.report, args.tilt, late=args.late_t, height=args.height_h))
        return
    if args.task == "combine":
        result = certify(args.pair)
        save(args.out, result)
    elif args.task == "join":
        result, _ = join(args.parent, json.loads(args.upper.read_bytes()))
        save(args.out, result)
    else:
        result = json.loads(args.path.read_bytes())
        if result["method"] == BRACKET:
            join(Path(result["certificate"]), result["pricing"], saved=result)
        else:
            verify_upper(result)
    if result["method"] == BRACKET:
        print("verified p*", result["p_star"], "a*", result["a_star"])
    else:
        print("verified a* upper", result["upper"])


if __name__ == "__main__":
    main()
