"""Independent arithmetic and path checks for the unrestricted triangular rule."""
import json
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import pairwise, product
from math import comb

import site_certificate_crosscheck as base
import site_rim_crosscheck as rim


def near(site):
    return base.neighbours("T", site)


def route(z, path):
    """Walk the distance-two arc from w to c, without using the producer's order."""
    w, a, b, c = path
    band = (near(a) | near(b))-near(z)-{z}
    assert len(band) == 5
    walk = [w]
    while band:
        nxt, = near(walk[-1]) & band
        walk.append(nxt)
        band.remove(nxt)
    assert c in near(walk[-1]) and walk[3] in near(a) & near(b)
    return walk[1:]


def guaranteed(s):
    """Enumerate the compulsory bypass patterns at fixed second-neighbour bits."""
    result = {}
    for a, b in product((False, True), repeat=2):
        mass = F()
        for g, m, h, n, k in product((False, True), repeat=5):
            reached = a and b
            if a and not b:
                reached = h and n and k
            if not a:
                reached = g and m and h and (b or (n and k))
            if reached:
                count = g+m+h+n+k
                mass += s**count*(1-s)**(5-count)
        result[a, b] = mass
    assert result[True, True] == 1
    assert result[False, False] <= min(result[False, True], result[True, False])
    return min(result[True, False], (1-s)*result[False, False]+s*result[False, True])


def jump_saving(s, last, chance):
    """Two routes with the middle contact closed; last bounds the other two starts."""
    # If the second contact has a parent, use a uniform Harris bound or
    # separate the a-closed case and cap it by the two remaining branches.
    hit = s**3+(1-s)*s**5
    better = s*s-(1-s)*min(1, last)*(s*s-s**5)
    return (1-s)*(s+(1-s)*chance)*max(hit, better)


def joint_credit(s, chance, closed, fee, multiplier, amount, *, fan):
    """Coefficients on M(u), e_w, M(x), M(y), e_r, in units of the charge at z."""
    alpha, beta = (F(v, multiplier) for v in amount)
    assert 0 <= alpha <= (1-chance)*closed and 0 <= beta <= closed+s*fee
    if beta:
        assert fan and chance == s**3
        base.check_fan(s)
    return ((1-s)*(alpha-beta), (1-chance)*beta-alpha,
            -(1-s+s*s)*beta, s*beta, beta)


def savings(plan, items, s, q, weights, types, i, *, pair=False, jump=False, joint=None):
    """Recompute the amounts subtracted from the old clipped charge vector."""
    pos = {(tuple(it["site"]), tuple(it["parent"])): j for j, it in enumerate(items)}
    links = {tuple(z): (tuple(w), tuple(u), tuple(x)) for (u, x), (z, w) in plan["paths"]}
    bypass = {tuple(z): list(map(tuple, path)) for z, path in plan["detours"]}
    interior = {tuple(z): list(map(tuple, path)) for z, path in plan["alternate"]}
    assert len(pos) == len(items) and len(links) == len(plan["paths"]) == len(plan["detours"])
    assert links.keys() == bypass.keys() == set(map(tuple, plan["eligible"]))
    depth = {tuple(z): k for z, k in plan["overflow"]}
    bonuses = {}
    if joint is not None:
        multipliers, extras = joint
        for kind, start, other, tag, amount in extras:
            assert kind in ("ready", "rejoin") and tag == 0
            assert all(type(n) is int for n in (start, other, tag, amount)) and amount > 0
            values = bonuses.setdefault((start, other), [0, 0])
            index = int(kind == "rejoin")
            assert values[index] == 0
            values[index] = amount

    def value(v, u):
        j = types.index([0, u[2]-v[2]])
        return q**v[2]*weights[j]/weights[i]

    saved = [value(tuple(it["site"]), tuple(it["parent"])) *
             (s**depth[tuple(it["site"])] if tuple(it["site"]) in depth else 0) for it in items]
    gain = guaranteed(s)
    for z, path in bypass.items():
        w, u, x = links[z]
        assert path[0] == w and set(path[1:]) == near(z)-near(u)-{u}
        assert items[pos[z, u]]["closed"] is None and items[pos[w, u]]["closed"] == list(x)
        walk = route(z, path)
        seen = set(walk)
        assert not seen & (near(u) | {u})
        now = w
        while now in links:
            nxt, _, v = links[now]
            assert nxt[2] > now[2] and not (seen-{nxt}) & (near(v) | {v})
            now = nxt
        b, c = path[2:]
        # In units of the complete entrance probability at the current root.
        union = s*value(b, z)+s*(1+s)*value(c, z)
        costs = [s*(1-s*s)*value(z, u), s*(1-s)*union]
        bounds = []
        for a, other in ((b, c), (c, b)):
            ring = near(a)-near(z)-{z}
            common, = ring & near(other)
            far, = ring-near(common)-{common}
            credit = s**2*(s*value(a, z)-s**2*value(far, a))
            costs.append(s*(1-s)*(union-credit))
            if pair:
                middle, = near(common) & near(far) & ring
                assert ring == {far, middle, common} and not ring & (near(u) | {u})
                # Bound the union by subtracting the overlap gained by
                # opening the other endpoint and common outer vertex.
                bounds.append(s*(value(b, z)+value(c, z))
                              - s**3*value(a, z) + s**4*(1-s)*value(far, a))
        assert min(costs) > 0
        fee = (1-gain)*min(costs)
        if pair:
            # b open: g,m,h suffice. Both a and b closed: all five.
            # Only b closed: use h,n,k. Keep these contributions separate.
            c_only = s*value(c, z)
            upper = (1-s**3)*(min(bounds)-(1-s)*c_only)
            upper += (1-s**5)*(1-s)*c_only
            upper += s*(1-s**3)*c_only
            fee = min(fee, s*(1-s)*upper)
        if jump and w in links:
            r, previous, y = links[w]
            assert x == previous and items[pos[r, y]]["closed"] is None
            assert items[pos[r, x]]["closed"] == list(y) and r not in near(z) | seen
            assert w not in near(y) | {y}
            # Walk both paths from their higher end. Earlier and later
            # exclusions have already been checked on the containing walk.
            g, m, h = walk[:3]
            for line in ((r, g, path[1], z), (r, g, m, h, b, z)):
                assert len(set(line)) == len(line)
                assert all(v in near(u0) for u0, v in pairwise(line))
                assert not (set(line[1:]) & (near(x) | near(y) | {x, y}))
            chance = F()
            if w in interior:
                # The complete in-mask incidence check is made by row_proof.
                inside = interior[w]
                assert 1 <= len(inside)-1 <= 3 and inside[0] == u and inside[-1] == y and x not in inside
                chance = s**(len(inside)-1)
            last = s*(value(b, z)+value(c, z))/value(z, u)
            saved[pos[z, u]] += jump_saving(s, last, chance)*value(z, u)
            if joint is not None:
                indices = pos[z, u], pos[w, u], pos[w, x], pos[r, y], pos[r, x]
                multiplier = multipliers[types.index(items[indices[0]]["target"])]
                coeff = joint_credit(s, chance, jump_saving(s, last, F(1)), fee/value(z, u),
                                     multiplier, bonuses.pop(indices[:2], (0, 0)), fan=list(w) in plan["fans"])
                for k, v in zip(indices, coeff, strict=True):
                    saved[k] += value(z, u)*v
            fee *= 1-s*chance
        assert 0 <= fee <= min(costs)
        saved[pos[w, u]] += min(costs)-fee
    assert not bonuses
    return saved


@lru_cache(maxsize=512)
def decreasing_layers(n, p):
    """Unnormalized binomial masses, starting at the all-open level."""
    a, b = p.numerator, p.denominator-p.numerator
    return [comb(n, j)*a**j*b**(n-j) for j in range(n, -1, -1)]


def tail_test(n, l, p, s, lower, high, line):
    """Check the dual upper bound on all tails by addition from the top."""
    assert 0 <= n <= 400 and 0 < l < p < s < 1 and 0 <= lower <= high <= 1
    grid = 2**96
    a, b, value = line
    assert all(type(v) is int and v >= 0 for v in line) and value <= grid
    x, y, z = [v.denominator**n for v in (l, p, s)]
    total = peak = 0
    for low, mid, top in zip(*(decreasing_layers(n, v) for v in (l, p, s)), strict=True):
        total += ((grid*top*y-a*mid*z)*x+b*low*y*z)
        peak = max(peak, total)
    cap = min(grid, a*high-b*lower+F(peak, x*y*z))
    assert value-1 < cap <= value
    return F(value, grid)


def priced(r, tube, s, bridges, witness):
    """Rebuild the old finite-length coefficients without charging any probabilities."""
    skeleton = dict(tube, p=str(s), selectors=[dict(it, num=0) for it in tube["selectors"]])
    proof = dict(witness, bridges=bridges, remainder_rule="max-over-selectors-v1",
                 overlap_rule="contact-branch-caps-v1", one_step_verified=False,
                 row_upper=["0"]*4, saved_lower=["0"]*4, remainder=["0"]*4)
    charges = []
    tilt = base.row_proof("T", dict(r, p=str(s), verified=False), {"kind": "reweighted", "proof": proof},
                          [F()]*4, charge_plan=(skeleton, charges))
    return tilt, charges


def price_budgets(r, tube, mixture, sets, source):
    """Rebuild charged rows in selector order independently of the sweep driver."""
    assert mixture["rule"] == "triangular-priced-remainder-v1"
    fraction = F(mixture["fraction"])
    assert 0 < fraction < 1
    refs = mixture["sources"]
    spec, pair, exact = [base.read(ref["path"], ref["sha256"]) for ref in refs]
    assert spec["method"] == "site-contact-charges-v1" and spec["family"] == tube["family"] == "T"
    assert spec["p"] == r["p"] == tube["p"] and spec["mask"] == tube["mask"]
    raw = dict(r, q=spec["tilt"], factors=spec["weights"])
    _, costs = priced(raw, tube, F(r["p"]), source["bridges"], dict(spec, ratio="1"))
    assert len(sets) == len(costs) == 4
    limits = []
    for data, engine, scale in ((pair, "pair", base.S), (exact, "integer", 2**96)):
        assert data["method"] == "site-priced-exit-v1" and data["engine"] == engine
        assert data["plan_sha256"] == refs[0]["sha256"] and data["scale"] == scale
        assert data["complete"] is True and data["frontier_pruning"] == "none"
        assert data["mode"] == "site" and data["rate_scale"] == 3
        assert all(data[k] == spec[k] for k in ("family", "mask", "tilt", "p"))
        header = {k: v for k, v in data.items() if k not in ("rows", "complete", "verified")}
        digest = sha256(json.dumps(header, sort_keys=True).encode("ascii")).hexdigest()
        values = []
        for row, items, prices in zip(data["rows"], sets, costs, strict=True):
            numbers = []
            for it, price in zip(items, prices, strict=True):
                assert price >= 0 and it["entrance"] == row["entrance"]
                identity = (tuple(it["site"]), tuple(it["parent"]),
                            None if it["closed"] is None else tuple(it["closed"]), tuple(it["target"]))
                numbers.append((identity, str(price)))
            assert row["selectors"] == len(numbers) and 0 < row["peak"] <= data["max_states"]
            assert sha256(repr(numbers).encode("ascii")).hexdigest() == row["prices_sha256"]
            fields = {k: v for k, v in row.items() if k != "prefix_sha256"}
            digest = sha256((digest+json.dumps(fields, sort_keys=True)).encode("ascii")).hexdigest()
            assert row["prefix_sha256"] == digest and type(row["upper_num"]) is int and row["upper_num"] > 0
            values.append(F(row["upper_num"], scale))
        assert data["verified"] is (max(values) < 1)
        limits.append(values)
    assert all(x <= y for x, y in zip(limits[1], limits[0], strict=True))
    return fraction, limits[0], costs


def extrapolated(r, tube, move, s, sets, unit, source):
    """Check both tube occupations, the unused budget and the initial contraction."""
    assert move["extension_rule"] == "increasing-tube-tails-v1" and move["grid"] == 2**96
    assert not {"tube_transfer", "mask_rule", "mask_inputs", "original_mask"} & move.keys()
    assert move["remainder_rule"] == "endpoint-balls-v1"
    left, right = [base.read(v["path"], v["sha256"]) for v in move["tube_pair"]]
    assert right == tube
    l, p = F(left["p"]), F(tube["p"])
    assert F(1, 4) <= l < p == F(r["p"]) < s < F(1, 2)
    for key in ("scale", "method", "family", "mask", "exit_rule", "frontier_pruning", "complete", "width"):
        assert left[key] == right[key]
    for a, b in zip(left["selectors"], right["selectors"], strict=True):
        assert dict(a, num=b["num"], peak=b["peak"]) == b
        assert type(a["num"]) is int and 0 < a["num"] <= base.S
    old = move["initial_witness"]
    anchor, charges = priced(r, tube, s, move["bridges"], old)
    mixed = "priced_remainder" in move
    if mixed:
        fraction, limits, costs = price_budgets(r, tube, move["priced_remainder"], sets, source)
    fixed = []
    for i, (row, items, prices, data, limit) in enumerate(zip(
            r["rows"], sets, charges, move["interpolation"], old["row_upper"], strict=True)):
        inside, _ = base.support("T", r, row, full=True)
        root = tuple(row["root_vertex"])
        low = [a for a in left["selectors"] if a["entrance"] == row["entrance"]]
        rem = F(row["weight_upper_num"], base.S)
        if mixed:
            rem += fraction*(limits[i]-rem)
        line, entries = [], []
        for j, (a, it, proof) in enumerate(zip(low, items, data["bounds"], strict=True)):
            v = tuple(it["parent"])
            c = None if it["closed"] is None else tuple(it["closed"])
            n = base.tube_count("T", inside, root, v, c, tube["width"])
            k = 1+int(v != root)
            cap = tube["max_states"]
            assert k <= n <= 400 and type(cap) is int and 1 <= it["peak"] <= cap <= 500000
            assert type(it["num"]) is int and 2**50 <= it["num"] <= base.S
            high = F(it["num"]+1, 2**84*(2**44-n*(cap+1)))
            mass = tail_test(n-k, l, p, s, F(a["num"], base.S)/l**k, min(F(1), high/p**k), proof)
            factor = unit(it, i)
            if mixed:
                factor += fraction*(costs[i][j]-factor)
            assert factor > 0
            entries.append((v, c, factor))
            rem -= factor*F(it["num"], base.S)*(1-p if c else 1)
            line.append((mass*s**k*(1-s if c else 1), 1/factor))
        rest = rim.check_layer_bound(inside, root, entries, p, s, rem, data["cutoff"], data["remainder_upper_num"])
        total = sum(m*c for (m, _), c in zip(line, prices, strict=True))
        peak = max(v*c for (_, v), c in zip(line, prices, strict=True))
        assert total+peak*rest == F(limit) < 1
        fixed.append((rest, line))
    return anchor, fixed


def verify(r, tube, move, source, mask_data):
    """Validate the old exponential estimate before using the new price vector."""
    p, s, raw_q = map(F, (r["p"], move["exit_occupation"], r["q"]))
    w = move["selector_witness"]
    rule = w["ring_rule"]
    joint = rule == "triangular-reached-parents-v4"
    assert joint or rule in ("triangular-outer-detour-v1", "triangular-outer-pair-v2", "triangular-two-contacts-v3")
    assert r["rate_scale"] == 3
    assert 0 < s < F(1, 2) and len(move["bridges"]) == 4
    types = [row["entrance"] for row in r["rows"]]
    assert types == [[0, -2], [0, -1], [0, 1], [0, 2]]

    def unit(it, i):
        j = types.index(it["target"])
        return raw_q**it["site"][2]*F(r["factors"][j])/F(r["factors"][i])

    if "extension_rule" in move:
        sets = [[it for it in tube["selectors"] if it["entrance"] == k] for k in types]
        bound, fixed = extrapolated(r, tube, move, s, sets, unit, source)
    elif "tube_transfer" in move:
        assert p < s and not {"tube_pair", "mask_inputs", "original_mask", "mask_rule"} & move.keys()
        assert move["bridges"] == source["bridges"] and len(move["tube_transfer"]) == 4
        initial = dict(move, selector_witness=move["initial_witness"])
        rows = [F(row["weight_upper_num"], base.S) for row in r["rows"]]
        bound = base.row_proof("T", r, {"proof": source, "kind": "reweighted"}, rows, initial)
    elif "tube_pair" in move:
        assert p < s and "mask_inputs" not in move and "original_mask" not in move
        old = move["initial_witness"]
        bound = rim.t_rows(r, dict(move, selector_witness=old))
        tube = base.read(move["tube_pair"][0]["path"], move["tube_pair"][0]["sha256"])
    else:
        assert s <= p and "initial_witness" not in move
        bound = F(source["tilt"])
    sets = [[it for it in tube["selectors"] if it["entrance"] == k] for k in types]

    if "mask_rule" in move:
        assert s < p and "original_mask" not in move
        fixed = mask_data("T", r, tube, move)
    elif "extension_rule" not in move:
        fixed = []
        for i, items in enumerate(sets):
            if "tube_transfer" in move:
                data = move["tube_transfer"][i]
                probs = [F(v, base.S) for v in data["upper_num"]]
                rem = F(data["remainder_upper_num"], base.S)
            elif "tube_pair" in move:
                data = move["interpolation"][i]
                # The old contraction just checked both tube bounds and the tail.
                probs = [F(b, 2**96) for _, b in data["bounds"]]
                rem = F(data["remainder_upper_num"], base.S)
            else:
                assert s == p and move["original_mask"] is True and move["bridges"] == source["bridges"]
                probs = [F(it["num"], base.S) for it in items]
                rem = F(r["rows"][i]["weight_upper_num"], base.S)
            line = []
            for it, probability in zip(items, probs, strict=True):
                mass = probability*(1-s if it["closed"] is not None else 1)
                line.append((mass, 1/unit(it, i)))
                if s == p:
                    rem -= mass*unit(it, i)
            assert rem >= 0
            fixed.append((rem, line))
    if "intermediate_witnesses" in move:
        stages = move["intermediate_witnesses"]
        assert joint and "extension_rule" in move and isinstance(stages, list) and stages
        for step in stages:
            assert step["ring_rule"] == rule and F(step["tilt"]) > bound
            bound = check_step(r, tube, move, s, types, sets, fixed, bound, step)
        assert F(w["tilt"]) > bound
    return check_step(r, tube, move, s, types, sets, fixed, bound, w)


def check_step(r, tube, move, s, types, sets, fixed, bound, w):
    """The anchor for this step must have been proved for these same entrance events."""
    rule = w["ring_rule"]
    joint = rule == "triangular-reached-parents-v4"
    assert set(w) == {"tilt", "ratio", "anchor", "ring_rule", "row_upper", "multiplier", "parent_dual"}
    # Preliminary clipping of the frozen calculation can only raise the
    # result after the signed corrections. Clip the final price once more.
    original = w
    if joint:
        terms = ("ready", "rejoin")
        original = dict(w, parent_dual=[[v for v in row if v[0] not in terms] for row in w["parent_dual"]])
    q, charges = priced(r, tube, s, move["bridges"], original)
    anchor = F(w["anchor"])
    assert 1 < anchor == min(q, bound) and q == F(w["tilt"])
    weights = [F(v)*a for v, a in zip(r["factors"], w["multiplier"], strict=True)]
    for i, (items, plan, prices, (rem, terms), limit) in enumerate(
            zip(sets, move["bridges"], charges, fixed, w["row_upper"], strict=True)):
        extra = (w["multiplier"], [v for v in w["parent_dual"][i] if v[0] in ("ready", "rejoin")]) if joint else None
        credit = savings(plan, items, s, q, weights, types, i, pair=rule != "triangular-outer-detour-v1",
                         jump=joint or rule == "triangular-two-contacts-v3", joint=extra)
        total = peak = F()
        for it, charge, saved, (a, b) in zip(items, prices, credit, terms, strict=True):
            h = it["site"][2]
            j = types.index(it["target"])
            correction = max(0, q**4 * anchor**(h-4)-q**h)*weights[j]/weights[i]
            assert (joint or saved >= 0) and a >= 0 and b >= 0
            final = max(0, charge-saved)+correction
            total += a*final
            peak = max(peak, b*final)
        assert total+peak*rem == F(limit) < 1
    return q
