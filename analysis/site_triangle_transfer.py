"""Reprice a fixed triangular sweep using the unrestricted continuation.

The old finite-length contraction provides the anchor. A second combination
of reach inequalities acts on the prices *after* the height correction.
The search can use a single report. Acceptance requires the original paired
contractions in site_price_transfer, independent coefficient checks here
and domination at every selector, including all originally free ones.
"""
from fractions import Fraction as Q

import site_certificate_crosscheck as independent
import site_priced_exit as direct
import site_triangle_check as check
import site_triangle_ring as ring
from site_exit_tubes import plan as tube_plan
from site_induced_exit import CLUSTER_RULE, entrance_types, row_graph
from site_parent_relations import forms, inequality
from site_priced_exit import require

METHOD = "site-triangular-late-prices-v1"
JOINT = ("ready", "rejoin")


def geometry(plan, old):
    """Build unweighted selector identities and the full, unpruned mask."""
    if not __debug__:
        raise RuntimeError("the independent pricing check needs assertions")
    p, anchor = Q(plan["p"]), Q(plan["tilt"])
    require(plan["family"] == "T" and plan["method"] == direct.PLAN and 0 < p < Q(1, 2),
            "need a subcritical triangular plan")
    mask = plan["mask"]
    record = direct.parameters("T", mask, p, anchor, list(map(Q, plan["weights"])))
    cell, types = entrance_types("T", CLUSTER_RULE)
    tube, tasks = tube_plan("T", mask, p, 1, 1)
    entries = [{"entrance": list(key), "site": list(z), "parent": list(u), "target": list(t),
                "closed": list(c) if c is not None else None, "num": 0, "peak": 0}
               for key, z, u, c, t, _ in tasks]
    tube.update(complete=True, selectors=entries)
    kernel, parents, links = direct.support(record, tube, [Q()] * 4)
    bridges = links["bridges"]
    record["rows"] = []
    sets, jumps = [], []
    for key, row, bridge in zip(types, old, bridges, strict=True):
        root, forbidden, graph = row_graph(cell, types, key, *mask)
        items = [e for e in entries if e["entrance"] == list(key)]
        require(root == row[0] and graph == row[1] and row[2] == [
            (tuple(t["site"]), tuple(t["parent"]), None if t["closed"] is None else tuple(t["closed"]),
             tuple(t["target"])) for t in items], "different T selector order")
        record["rows"].append({"entrance": list(key), "root_vertex": list(root),
                               "forbidden": list(forbidden), "vertices": len(graph[0]),
                               "edges": len(graph[1]), "paired_exits": sum(t["closed"] is not None for t in items)})
        ring.check_routes(bridge)
        sets.append(items)
        jumps.append(ring.jumps(bridge, items, p))
    return record, tube, kernel, parents, bridges, sets, jumps


def late_prices(charges, law, s, dual):
    """Prices are in unweighted probability units, before division by x[i]."""
    unused = set(law.relations)
    result = list(charges)
    for item in dual:
        key, value = tuple(item[:-1]), item[-1]
        require(len(item) == 5 and all(type(a) is int for a in item[1:]) and key in unused
                and value > 0, "invalid late reach multiplier")
        unused.remove(key)
        for k, amount in inequality(key, s):
            result[k] += value*amount
    return [max(Q(), v) for v in result]


def replay(data, offer):
    """Reconstruct in probability units, validating each late relation on the graph."""
    record, tube, _, _, bridges, sets, _ = data
    s = Q(record["p"])
    x = offer["multiplier"]
    types = [r["entrance"] for r in record["rows"]]
    weights = [a*Q(b) for a, b in zip(x, record["factors"], strict=True)]
    early = offer["parent_dual"]
    before = dict(offer, parent_dual=[[e for e in row if e[0] not in JOINT] for row in early])
    tilt, original = check.priced(record, tube, s, bridges, before)
    anchor = Q(record["q"])
    assert 1 < anchor == Q(offer["anchor"]) < tilt
    result = []
    for i, (items, bridge, base, dual) in enumerate(zip(sets, bridges, original, offer["late"], strict=True)):
        bonuses = x, [e for e in early[i] if e[0] in JOINT]
        savings = check.savings(bridge, items, s, tilt, weights, types, i, pair=True, jump=True, joint=bonuses)
        inside, _ = independent.support("T", record, record["rows"][i], full=True)
        records = []
        for item, cost, gain in zip(items, base, savings, strict=True):
            j = types.index(item["target"])
            h = item["site"][2]
            penalty = max(0, tilt**4 * anchor**(h-4)-tilt**h)*weights[j]/weights[i]
            closed = item["closed"]
            price = (max(0, cost-gain)+penalty)*x[i]
            records.append((tuple(item["site"]), tuple(item["parent"]),
                            None if closed is None else tuple(closed), Q(1), Q(), price))
        # No branch or fan data here. Only reach relations are admissible,
        # checked by graph distance and the actual adjacent parent identities.
        charges = []
        independent.parent_prices("T", inside, s, records, dual, [], charges=charges)
        result.append([a/x[i] for a in charges])
    return result


def reconstruct(plan, old, offer, *, data=None):
    """Check all coefficients from scratch without an LP or a probability estimate."""
    if data is None:
        data = geometry(plan, old)
    _, _, kernel, parents, _, _, jumps = data
    s, anchor, tilt = map(Q, (plan["p"], plan["tilt"], offer["tilt"]))
    x = offer["multiplier"]
    require(set(offer) == {"method", "family", "mask", "p", "weights", "tilt", "anchor", "ratio",
                           "multiplier", "parent_dual", "late"} and offer["method"] == METHOD
            and all(offer[k] == plan[k] for k in ("family", "mask", "p", "weights"))
            and 1 < anchor == Q(offer["anchor"]) < tilt == anchor*Q(offer["ratio"])
            and len(x) == len(offer["parent_dual"]) == len(offer["late"]) == 4
            and all(type(v) is int and v > 0 for v in x), "invalid T transfer")
    rows = []
    for i, (row, law, steps, dual, late) in enumerate(zip(kernel, parents, jumps, offer["parent_dual"],
                                                         offer["late"], strict=True)):
        caps = []
        ratio = tilt/anchor
        terms = ring.modified_terms(row, law, ratio, tilt, anchor, s, pair=True, jump=steps, joint=caps)
        early, kept = ring.joint_prices(row, law, terms, s, ratio, tilt, x, dual, caps, False)
        require(kept == dual, "changed T multipliers")
        total = [(a+v*x[j])*b for a, (j, v), b in zip(early, terms[3], law.base, strict=True)]
        prices = late_prices(total, law, s, late)
        rows.append((*old[i][:3], [v/x[i] for v in prices]))
    require(replay(data, offer) == [row[3] for row in rows], "independent late charge check failed")
    return rows


def propose(plan, old, upper, tilt, data):
    """Solve for one shared vector and two successive lists of multipliers.

    B is the original signed price, C adds all changes to it. The clipped
    price max(0,max(0,B)+C-B) is max(0,C,C-B). The reach variables in
    the last pass enter only after that epigraph and the height surcharge.
    """
    import numpy as np
    from scipy.sparse import coo_matrix
    from site_rim_bound import solve

    _, _, kernel, parents, _, _, jumps = data
    s, anchor = Q(plan["p"]), Q(plan["tilt"])
    require(tilt > anchor and len(upper) == 4 and all(0 < u < 1 for u in upper), "bad T trial")
    guess = plan["multiplier"]

    def cost(form):
        return sum(v*guess[j] for j, v in form)

    ratio = tilt/anchor
    entries, positions = [], []
    columns, lines = 5, 0
    for i, (row, law, steps) in enumerate(zip(kernel, parents, jumps, strict=True)):
        caps = []
        terms = ring.modified_terms(row, law, ratio, tilt, anchor, s, pair=True, jump=steps, joint=caps)
        before = forms(row, law, ratio, tilt, s)[0]
        offset = lines
        for pieces, original, (j, fee), paid, unit in zip(terms[0], before, terms[3], old[i][3],
                                                        law.base, strict=True):
            chosen = [pair for term in pieces for pair in min(term, key=cost)]
            for line in (lines, lines+1):
                entries.extend((line, k, float(v)) for k, v in chosen)
                entries.append((line, columns, -1.))
            entries.extend((lines+1, k, -float(v)) for term in original for k, v in min(term, key=cost))
            entries.extend([(lines+2, columns, 1.), (lines+2, j, float(fee)),
                            (lines+2, i, -float(paid/unit/upper[i])),
                            (lines+2, 4, float(paid/unit) if paid else .001)])
            lines += 3
            columns += 1
        indices = {}
        for k, rule in terms[2].items():
            indices[k] = columns
            entries.append((lines, columns, 1.))
            entries.extend((lines, j, -float(v)) for j, v in max(rule.ceilings, key=cost))
            if rule.extra is not None:
                entries.append((lines, indices[rule.extra], -1.))
            for j, v in rule.shift:
                entries.append((offset+3*j, columns, float(v/law.base[j])))
                if k[0] in JOINT:
                    entries.append((offset+3*j+1, columns, float(v/law.base[j])))
            lines += 1
            columns += 1
        late = {}
        for k in law.relations:
            late[k] = columns
            entries.extend((offset+3*j+2, columns, float(v/law.base[j])) for j, v in inequality(k, s))
            columns += 1
        positions.append((indices, late, terms, caps))
    ii, jj, vv = zip(*entries, strict=True)
    matrix = coo_matrix((vv, (ii, jj)), shape=(lines, columns)).tocsr()
    objective = np.zeros(columns)
    objective[4] = -1
    norm = np.zeros((1, columns))
    norm[0, :4] = 1
    sol = solve(objective, matrix, np.zeros(lines), A_eq=norm, b_eq=[4],
                bounds=[(.01, None)]*4+[(None, None)]+[(0, None)]*(columns-5))
    if not sol.success or sol.x[4] <= 0:
        return None
    vals = [round(v*10**13) for v in sol.x.tolist()]
    x = vals[:4]
    early, late_rows = [], []
    for i, (indices, late, terms, caps) in enumerate(positions):
        cuts = {}
        for k, idx in indices.items():
            amount = min(vals[idx], terms[2][k].limit(x, cuts))
            if amount > 0:
                cuts[k] = amount
        _, kept = ring.joint_prices(kernel[i], parents[i], terms, s, ratio, tilt, x,
                                    [[*k, v] for k, v in cuts.items()], caps, True)
        early.append(kept)
        late_rows.append([[*k, vals[j]] for k, j in late.items() if vals[j] > 0])
    return {"method": METHOD, "family": "T", "mask": plan["mask"], "p": plan["p"],
            "weights": plan["weights"], "anchor": str(anchor), "tilt": str(tilt), "ratio": str(ratio),
            "multiplier": x, "parent_dual": early, "late": late_rows}
