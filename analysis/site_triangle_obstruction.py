"""A lower bound on what the T402/T404 row *test* has to charge.

This is a finite obstruction for a particular sufficient criterion. It
does not give a bound on any physical rate. See Section 6.25 of the
certificate report for the comparison with arbitrary positive weights.
"""
import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

from site_crossover_certificate import reciprocal_log_bound
from site_endpoint_bounds import graphs, layer_bound, layer_cut, selector_layers
from site_exit_tubes import plan, validate
from site_induced_exit import CLUSTER_RULE, validate_rows
from site_mask_interpolation import masses
from site_occupation_shift import row_cuts
from site_price_obstruction import shadow, steps
from site_priced_exit import checked, parameters, reconstruct, require, save, support
from site_strip_certify import SCALE
from site_triangle_ring import JUMP_RULE, READY_RULE, check_routes, jumps

MASK = [9, -10, 15]
LOW, HIGH = Q(201, 500), Q(101, 250)
PROBES = (
    (LOW, HIGH, Q(543, 500), (10000, 8809, 6234, 4887)),
    (HIGH, Q(409, 1000), Q(541, 500), (10000, 8847, 6393, 5101)),
)


def read_pair(exit_path, tube_path, p):
    raw, frozen = exit_path.read_bytes(), tube_path.read_bytes()
    doc, tube = json.loads(raw), json.loads(frozen)
    rec, = doc["results"].values()
    require(doc["method"] == "site-finite-box-v2" and doc["family"] == "T"
            and rec["complete"] is True and rec["frontier_pruning"] == "none"
            and rec["scale"] == SCALE and rec["exit_rule"] == CLUSTER_RULE
            and rec["rate_scale"] == 3 and Q(rec["p"]) == p
            and [rec["mask"][k] for k in ("radius", "bottom", "top")] == MASK
            and min(map(Q, rec["factors"])) > 0 and Q(rec["q"]) > 1,
            "wrong T mask or occupation")
    validate_rows("T", rec, rows_only=True)
    validate(tube, *plan("T", MASK, p, tube["width"], tube["max_states"]))
    require(tube["width"] == 10, "wrong tube width")
    refs = [{"path": path.as_posix(), "sha256": sha256(data).hexdigest()}
            for path, data in ((exit_path, raw), (tube_path, frozen))]
    return rec, tube, refs


def check_tail_capacity(high, tube):
    """Neither upward transport truncates the residual budget at its source."""
    for i, ((root, adj), (_, maximum, *_), row) in enumerate(zip(
            graphs("T", high), row_cuts("T", high), high["rows"], strict=True)):
        items = [it for it in tube["selectors"] if it["entrance"] == row["entrance"]]
        entries, residual = masses(high, tube, i)
        require(0 < residual <= HIGH*maximum, "short tube-transfer budget")
        layers = selector_layers(adj, root, items, [w for w, _ in entries])
        require(layer_bound(layers, HIGH, *layer_cut(layers, HIGH, residual)) == residual,
                "short endpoint-layer budget")
        require(all(0 < Q(it["num"], SCALE) <= HIGH**2 and it["parent"] != list(root)
                    for it in items), "invalid two-endpoint probability")


def extra_budget(right, cell, plan_path, report_path):
    """Show the same direction fits a second budget, for any mixing fraction.

    The recorded integer upper bound is a floor on any accepted primary
    budget. No assumption about a successful primary sweep is needed.
    """
    rec, tube, _ = right
    spec = json.loads(plan_path.read_bytes())
    report = checked(plan_path, report_path)
    require(spec["family"] == "T" and spec["mask"] == MASK and Q(spec["p"]) == HIGH
            and report["engine"] == "integer" and Q(cell["lo"]) == HIGH, "wrong T price source")
    rows = []
    for row, saved, (_, _, entries, costs) in zip(
            cell["rows"], report["rows"], reconstruct(spec), strict=True):
        items = [it for it in tube["selectors"] if it["entrance"] == saved["entrance"]]
        require(entries == [tuple(tuple(it[k]) if it[k] is not None else None
                                  for k in ("site", "parent", "closed", "target")) for it in items],
                "wrong selector identity")
        known = sum(Q(it["num"], SCALE)*c*(1-HIGH if it["closed"] else 1)
                    for it, c in zip(items, costs, strict=True))
        floor = Q(saved["upper_num"], report["scale"])
        # The two disjoint two-edge paths were checked in check_tail_capacity.
        capacity = sum(HIGH**6*c*(1-HIGH if it["closed"] else 1)
                       for it, c in zip(items, costs, strict=True))
        require(known > 0 and 1 < Q(row["scale"]) <= floor/known and floor-known <= capacity,
                "extra T budget does not admit this direction")
        rows.append({"prices": list(map(str, costs)), "ratio": str(floor/known)})
    require(len(rows) == len(rec["rows"]) == 4, "missing priced row")
    return {"sources": [{"path": p.as_posix(), "sha256": sha256(p.read_bytes()).hexdigest()}
                        for p in (plan_path, report_path)], "rows": rows}


def two_starts(first, far, lo, hi, *, middle=False):
    """Lower bound on each of the two orders of the last-neighbour estimate."""
    a, b = first
    x, y = far
    c = lo**2*(1-hi if middle else 1)
    costs = ((1-hi**2)*a+b+c*x, a+(1-hi**2)*b+c*y)
    return min(costs) if middle else min(a+b, *costs)


def detour(first, far, lo, hi, chance, *, joint=None):
    """Two coefficients on the first and shared selector, in centre units."""
    # The closed-middle coefficient decreases in readiness. At fixed
    # readiness bound the subtraction and the payback separately.
    ready = hi+(1-hi)*chance if chance is not None else Q()
    if joint is not None:
        # Optimise the two optional corrections on one shadow direction.
        # The common reach contributes to both disjoint states of w.
        m, e, reached = joint
        require(chance == hi**3 and 0 < e <= (1-hi)*m and 0 <= reached <= e,
                "invalid shared joint mass")
        reached = max(chance*e, reached)
        ready = (m-e+reached)/m
        chance = reached/e
    direct = (1-hi)*(1-ready*hi**2+(1-hi)*ready*(lo**2-hi**5)*min(1, sum(first)))
    bypass = hi**3*(hi+(1-lo)*hi**2)
    base = two_starts(first, far, lo, hi)+lo*first[1]
    older = (1-bypass)*min(lo*(1-hi**2), lo*(1-hi)*base)
    pair = two_starts(first, far, lo, hi, middle=True)+lo*first[1]
    newer = lo*(1-hi)*((1-hi**3)*pair+(1-hi)*(lo**3-hi**5)*first[1])
    fee = (1-hi*(chance or 0))*min(older, newer)
    require(direct > 0 and fee > 0 and lo**3 >= hi**5, "invalid detour interval")
    return direct, fee


def charges(groups, law, m, chances, lo, hi, q, *, reached=False):
    """Lower the signed total after grouping terms by the generating site."""
    costs = m.copy()
    fans = {k: (v, x) for k, v, x in law.fans}
    require(set(fans) == {k for k, *_ in law.joint} and len(fans) == len(law.joint)
            and set(fans).isdisjoint(law.shared) and chances.keys() <= law.shared.keys(),
            "different triangular profiles")
    for k, (_, _, rule, cap, j) in enumerate(groups):
        require(k == j and (k in law.shared or (rule is None and (k in fans or cap == 1))),
                "unexpected nontrivial price")
    signed_fans = {}
    for k, length, credit, signed in law.joint:
        v, x = fans[k]
        u = signed[2][0]
        require(length == 3 and credit is None
                and signed == ((k, 1), (x, 1), (u, -1), (law.shared[u], 1)),
                "wrong fan signs")
        e = sum(m[j]*sign for j, sign in signed)
        b = m[v]+m[x]-hi*m[u]
        joint = max(0, hi**3*e/(1+hi**2), e-(1-hi)*b)
        require(b >= 0 and joint <= m[k], "fan has no nonnegative decomposition")
        children, outer = zip(*law.branches[k], strict=True)
        price = two_starts(steps(children, q, lo, 1), steps(outer, q, lo, 2), lo, hi)
        costs[k] = m[k]-joint+(1-hi)*min(1, price)*joint
        signed_fans[k] = (x, u, signed[-1][0])
    for k, other in law.shared.items():
        family, outer, children = groups[k][2]
        require(family == "T", "wrong detour")
        first, far = steps(children, q, lo, 1), steps(outer, q, lo, 2)
        additional = None
        if reached and k in chances:
            y, x, second = signed_fans[other]
            # Use the generating selector even where another first
            # selector represents the very same boundary parent.
            b = m[k]+m[y]-hi*m[x]
            require(b >= 0, "negative fan correction")
            bound = m[other]+m[y]-m[x]+m[second]-(1-hi)*b
            additional = (m[k], m[other], max(0, bound))
        direct, fee = detour(first, far, lo, hi, chances.get(k), joint=additional)
        costs[k] = m[k]*direct+m[other]*fee
    require(min(costs) >= 0, "negative centre")
    return costs


def allowance(left, right, i, hi):
    """A lower bound on the capacities of the *pricing test*, not on reaches."""
    a, x = masses(*left[:2], i)
    b, y = masses(*right[:2], i)
    if hi <= HIGH:
        # Weighted AM-GM cancels the old price ratio at each selector.
        # The multiplier on the residual is at least 1/max(u,v).
        return [(min(m/u, n/v), max(u, v)) for (u, m), (v, n) in zip(a, b, strict=True)], min(x, y)
    # The two forced endpoints pay (s/p)^2, enough to cover even a
    # prescribed closure; the layer cutoff pays at least its source.
    require(hi <= Q(1, 2), "occupation above one half")
    return [(n/v, v) for v, n in b], y


def expand(m, fixed, residual, *, scale_cap=None):
    """Scale one feasible homogeneous direction until the budget is exhausted."""
    require(min(m) > 0 and min(v for _, v in fixed) > 0 and residual > 0, "empty direction")
    ordered = sorted((a/z, w*z) for z, (a, w) in zip(m, fixed, strict=True))
    budget, slope = residual, Q()
    for start, cost in ordered:
        if start*slope >= budget:
            break
        budget += start*cost
        slope += cost
    # Only use the rounded-down proposal after a direct budget check.
    ratio = Q((budget*10**5)//slope, 10**5)
    if scale_cap is not None:
        ratio = min(ratio, scale_cap)
    scaled = [ratio*v for v in m]
    spent = sum(w*max(0, z-a) for z, (a, w) in zip(scaled, fixed, strict=True))
    require(ratio > 0 and 0 <= spent <= residual, "excess mass")
    return scaled, ratio


def compare(left, right, lo, hi, q, vector, *, reached=False, caps=None, endpoint_gain=False):
    require(LOW <= lo <= hi <= Q(1, 2) and not lo < HIGH < hi and q > 1
            and len(vector) == 4 and min(vector) > 0, "invalid probe")
    rec, tube, _ = left if lo < HIGH else right
    require(not endpoint_gain or lo > HIGH, "gain requires upward transport")
    # A conditional tube needs two open endpoints, with at most one
    # prescribed closure. Every residual cutoff has at least the root.
    gain = lo/HIGH if endpoint_gain else Q(1)
    record = parameters("T", MASK, Q(rec["p"]), q, list(map(Q, vector)))
    kernel, laws, links = support(record, tube, [Q(10**6)]*4)
    rows = []
    for i, (row, law, bridge) in enumerate(zip(kernel, laws, links["bridges"], strict=True)):
        items = [it for it in tube["selectors"] if it["entrance"] == rec["rows"][i]["entrance"]]
        check_routes(bridge)
        chances = jumps(bridge, items, hi)
        m = shadow(law, [Q(it["num"], SCALE) for it in items], lo, hi)
        require(m is not None, "no common marginal direction")
        m, scale = expand(m, *allowance(left, right, i, hi), scale_cap=caps[i] if caps else None)
        costs = charges(tuple(row), law, m, chances, lo, hi, q, reached=reached)
        terms = [gain*v*c for v, c in zip(law.base, costs, strict=True)]
        total = sum(terms)
        slope = sum((key[1]-4)*v for key, v in zip(row, terms, strict=True))
        require(total > 1 and slope >= 0, f"inconclusive row {i}: {float(total)}, {float(slope)}")
        rows.append({"scale": str(scale), "ratio": str(total), "log_slope": str(slope)})
    require(len(rows) == 4, "missing comparison")
    result = {"lo": str(lo), "hi": str(hi), "q": str(q), "vector": list(vector), "rows": rows,
              "endpoint_must_exceed": reciprocal_log_bound(q**3, lower=True)}
    if endpoint_gain:
        result["endpoint_gain"] = str(gain)
    return result


def obstruction(low_exit, low_tube, high_exit, high_tube, *, reached=False, priced=None, through_416=False,
                through_420=False):
    left = read_pair(low_exit, low_tube, LOW)
    right = read_pair(high_exit, high_tube, HIGH)
    check_tail_capacity(*right[:2])
    for a, b in zip(left[1]["selectors"], right[1]["selectors"], strict=True):
        require(dict(a, num=b["num"], peak=b["peak"]) == b, "different T selectors")
    if through_416 or through_420:
        require(not (through_416 and through_420), "choose one range")
        require(reached and priced, "the extended comparison requires v4 and the T404 price report")
        # Reuse the feasible scales of the shorter cell. The new endpoint
        # changes the secondary masses, so recheck both budgets from scratch.
        caps = [Q(n, 100000) for n in (121508, 121858, 123664, 124678)]
        cells = [compare(left, right, *PROBES[0], reached=True)]
        if through_420:
            split = Q(103, 250)
            cells.append(compare(left, right, HIGH, split, Q(271, 250), PROBES[1][3],
                                 reached=True, caps=caps))
            cells.append(compare(left, right, split, Q(21, 50), Q(10821, 10000), PROBES[1][3],
                                 reached=True, caps=caps, endpoint_gain=True))
        else:
            cells.append(compare(left, right, HIGH, Q(52, 125), PROBES[0][2], PROBES[1][3],
                                 reached=True, caps=caps))
    else:
        cells = [compare(left, right, *probe, reached=reached) for probe in PROBES]
    result = {"method": "site-triangular-row-obstruction-v1", "verified": True, "family": "T", "mode": "site",
              "mask": MASK, "scale": 3, "rule": READY_RULE if reached else JUMP_RULE,
              "sources": left[2]+right[2], "intervals": cells,
              "scope": "T402/T404 same-mask Young test, T404 unchanged or transported upwards "
                       "by a single tube or increasing tube tails; one-step row maximum only"}
    if priced:
        result["extra_budget"] = extra_budget(right, cells[1], *priced)
        for cell in cells[2:]:
            require(all(1 < Q(r["scale"]) <= Q(b["ratio"])
                        for r, b in zip(cell["rows"], result["extra_budget"]["rows"], strict=True)),
                    "second budget too small for a later interval")
        result["scope"] += "; includes all raw/charged T404 mixtures in the increasing-tail test"
    if through_416 or through_420:
        result["through"] = cells[-1]["hi"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("low_exit", "low_tube", "high_exit", "high_tube"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--reached-t", action="store_true", help="also permit the two reached-parent corrections")
    parser.add_argument("--priced", nargs=2, type=Path, metavar=("PLAN", "INTEGER"),
                        help="include any mixture with this T404 charged sweep in the increasing-tail test")
    extent = parser.add_mutually_exclusive_group()
    extent.add_argument("--through-416", action="store_true",
                        help="extend the mixed v4 obstruction to the T11 probe at 52/125")
    extent.add_argument("--through-420", action="store_true",
                        help="use three cells and the endpoint factors up to 21/50")
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--out", type=Path)
    choice.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = obstruction(args.low_exit, args.low_tube, args.high_exit, args.high_tube,
                         reached=args.reached_t, priced=args.priced, through_416=args.through_416,
                         through_420=args.through_420)
    if args.check:
        require(result == json.loads(args.check.read_bytes()), "modified T obstruction")
    else:
        save(args.out, result)
    for cell in result["intervals"]:
        print(cell["lo"], cell["hi"], "minimum ratio and slope",
              *(float(min(Q(v[k]) for v in cell["rows"])) for k in ("ratio", "log_slope")),
              "test endpoint must exceed", cell["endpoint_must_exceed"])
    if args.priced:
        print("priced ratios", [float(Q(row["ratio"])) for row in result["extra_budget"]["rows"]])
    print("Finite test only.", sha256((args.check or args.out).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
