"""Exterior honeycomb face with unrestricted paths and two exponential weights.

The weaker weight makes the supremum finite. Its row must contract using
the *same* contact payments as the stronger weight. See Section 6.17 of
reports/site_crossover_certificate.md.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

import site_rim_bound as rim
from site_contact_profiles import _partitions
from site_exit_replay import neighbours
from site_priced_exit import require

RULE = "outer-hexagon-two-weights-v1"
METHOD = "site-outer-hexagon-v1"
ENDS = "open-rim-endpoints-v1"
PAIRS = "open-rim-pairs-v1"


@lru_cache(maxsize=1)
def endpoint_fees():
    """Charge the two ends of an open component. See Section 6.18."""
    unit = 180
    fees = {4: 180, 5: 90, 6: 90, 7: 60, 12: 90, 13: 0, 14: 60, 15: 30,
            20: 90, 21: 0, 22: 0, 23: 0, 28: 60, 29: 0, 30: 30, 31: 0}
    for mask, price in fees.items():
        require(price == fees[int(f"{mask:05b}"[::-1], 2)]
                and 0 <= price <= unit//mask.bit_count(), "incorrect endpoint price")
        # A newly visible contact must be farther than the last hit on
        # that arm. Adding an arbitrary interior reach need not save money.
        for bit, farther in ((1, 0), (2, 1), (8, 16), (16, 0)):
            if not mask & farther:
                require(fees[mask | bit] <= price, "price increases along an open arm")
    return unit, fees


def check_pair_fees(rows):
    """Every shared edge pays at least the two old endpoint contributions."""
    _, fees = endpoint_fees()
    require(len(rows) == 16, "missing bypass assignments")
    for pair in rows:
        require(len(pair) == 2, "expected two orientations")
        for side in pair:
            require(len(side) == 8 and all(type(v) is int and 0 <= v <= 180 for v in side),
                    "invalid paired payment")
            for k, bit in product(range(8), (1, 2, 4)):
                # LL can only become visible after the nearer site L.
                if bit != 2 or not k & 1:
                    require(side[k | bit] <= side[k], "increasing paired payment")
        for a, b, c, d in product(range(2), repeat=4):
            price = pair[0][a+2*b+4*c] + pair[1][d+2*c+4*b]
            require(price >= fees[12+a+2*b+16*c]+fees[12+d+2*c+16*b],
                    "insufficient paired payment")


@lru_cache(maxsize=1)
def pair_fees():
    """One feasible proposal. The integer checks do not depend on how it was found."""
    default = (90, 0, 60, 30, 60, 0, 30, 0)
    none = (0,)*8
    all_cost = (180, 90, 120, 90, 120, 60, 60, 30)
    split = (150, 60, 90, 60, 90, 30, 30, 0), (30, 0, 30, 0, 30, 0, 30, 0)
    # Common bits l,a,c,b in increasing bit order at the type-1 end.
    rows = [(default, default), (all_cost, none)]*2 + [
        (default, default), ((125, 35, 65, 35, 90, 30, 30, 0), (56, 0, 30, 0, 56, 0, 30, 0)),
        (default, default), ((110, 20, 50, 20, 80, 20, 50, 20), (71, 11, 41, 11, 71, 11, 11, 0)),
        (none, all_cost), split, (none, all_cost), split, (none, all_cost), split,
        ((95, 5, 60, 30, 35, 0, 30, 0), (86, 0, 86, 56, 60, 0, 30, 0)),
        ((120, 30, 60, 30, 90, 30, 30, 0), (60, 0, 30, 0, 60, 0, 30, 0))]
    check_pair_fees(rows)
    return tuple(rows)


def check_components(plan, items, inside):
    """All open routes within a component must avoid the destination's other exits."""
    parents = {tuple(a["site"]): tuple(a["parent"]) for a in items}
    profile = {tuple(z) for z, *_ in plan["five"]}
    arcs = defaultdict(dict)
    for _, path in plan["paths"]:
        z, w = tuple(path[0]), tuple(path[-1])
        arcs[z][w] = tuple(map(tuple, path))
    require(profile <= parents.keys() and arcs.keys() <= parents.keys(), "unknown contact")
    seen = set()
    for start in sorted(parents):
        if start in seen:
            continue
        sites = [start]
        seen.add(start)
        route = {start}
        pairs = set()
        for z in sites:
            require(len(arcs[z]) <= 2, "branched rim")
            for w, path in sorted(arcs[z].items()):
                require(z != w and arcs[w].get(z) == path[::-1], "irreversible rim arc")
                route.update(path)
                if w not in seen:
                    seen.add(w)
                    sites.append(w)
                if z not in profile and w not in profile and z not in pairs and w not in pairs:
                    pairs.update((z, w))
        require(not route & inside and all(neighbours("H", parents[z]) & route == {z}
                                            for z in sites), "route hits another exit of a parent")
        if all(len(arcs[z]) == 2 for z in sites):
            require(len(pairs) >= 10, "need five disjoint corner pairs on a closed rim")


@lru_cache(maxsize=1)
def functions():
    """Flood t,a,v,b,c from the target block. Internal edges are a-c and b-c."""
    slots = (0, 0, 1, 2, 2, 3, 4)

    def bits(block):
        return sum(1 << i for i in {slots[j] for j in block})

    result = set()
    for source, *parts in _partitions(((),), range(7)):
        if not source:
            continue
        start = bits(source)
        links = [18, 24, *(bits(g) for g in parts if len(g) > 1)]
        outcomes = []
        for opened in range(32):
            hit = opened & start
            while True:
                prev = hit
                for link in links:
                    if hit & link:
                        hit |= opened & link
                if hit == prev:
                    break
            outcomes.append(int(bool(hit & 3))+2*int(bool(hit & 12)))
        result.add(tuple(outcomes))
    return sorted(result)


@lru_cache(maxsize=4)
def exterior(d, p, ends=False, pair=0):
    """Average the four remaining rim bits separately by Harris's inequality."""
    require(d in (1, 2) and 0 < p < 1, "invalid exterior face")
    require(pair == 0 or (pair in (1, 2) and d == 1 and ends), "invalid paired face")
    rim.check_cover(True)
    unit, fees = endpoint_fees() if ends else rim.payments(True)
    a, den = p.numerator, p.denominator
    b = den-a

    def runs(x, y):
        if not x or not y:
            return [(x, den**2)]
        return [(2, b*den), (3, a*b), (4, a*a)]

    data = []
    for left, right, mask in product(range(2), range(2), range(32)):
        n = left+right+mask.bit_count()
        prob = a**n*b**(7-n)
        cost = [0]*16
        second = (mask >> (3 if d == 1 else 2)) & 1
        if pair:
            code = left+(mask & 2)+((mask & 16) >> 2)+(mask & 8)
            if pair == 2:
                code = int(f"{code:04b}"[::-1], 2)
            paired = pair_fees()[code][pair-1]
        for (l, x), (r, y) in product(runs(left, mask & 1), runs(right, second)):
            seen = 4+int(l == 4)+2*int(l >= 4-d)+8*int(r >= d)+16*int(r == 4)
            for j, h in enumerate(rim.HITS[:16]):
                word = h & seen
                fee = paired[(word & 3)+((word & 16) >> 2)] if pair and word & 8 else fees[word]
                cost[j] += x*y*prob*fee
        data.append((left, right, mask, prob, cost))
    rows = []
    for rule in functions():
        amounts, costs = [0]*9, [0]*32
        for left, right, mask, prob, cost in data:
            x, y = left & rule[mask], right & (rule[mask] >> 1)
            if not (x or y):
                continue
            amounts[0] += prob
            for j, (branch, closed) in enumerate(((x, 0), (y, 0), (x, 1), (y, 4),
                                                   (x, 2), (y, 8), (x, 17), (y, 20)), 1):
                if branch and not mask & closed:
                    amounts[j] += prob
            clear = rule[mask & ~4] & (left+2*right)
            for j, v in enumerate(cost):
                costs[j] += v
                if clear:
                    costs[j+16] += v
        for j in range(3, 9):
            k = 1 if j < 7 else 2
            require(amounts[j] % b**k == 0, "incorrect conditional probability")
            amounts[j] = amounts[j]//b**k*den**k
        rows.append((tuple(v*unit*den**4 for v in amounts), tuple(costs)))
    return rows


def face(z, parent, left, right, d, other_parent):
    """Validate all incidences used by the nine resource inequalities."""
    require(len(left) == len(right) == 4 and len({z, *left, *right}) == 9,
            "invalid outer arms")
    first = left[0], right[0]
    blocked = left[1], other_parent if d == 1 else right[1]
    require(neighbours("H", z) == {parent, *first}, "wrong outer start")
    free = []
    for y, t in zip(first, blocked, strict=True):
        g, = neighbours("H", y)-{t, z}
        free.append(g)
    mid, = neighbours("H", free[0]) & neighbours("H", free[1])
    patch = [blocked[0], free[0], blocked[1], free[1], mid]
    sites = set(patch)
    require(len(sites) == 5 and not sites & ({z, *first, parent} | neighbours("H", parent))
            and sites & set(left+right) == {left[1], right[1]}
            and (d == 2 or free[1] == right[1]), "incorrect exterior face")
    for u, targets in zip(patch, ((), (mid,), (), (mid,), tuple(free)), strict=True):
        require(neighbours("H", u) & sites == set(targets), "extra outer edge")
    third = []
    for y, v in zip(first, free, strict=True):
        w, = neighbours("H", v)-{mid, y}
        third.append(w)
    return [(z, y, 1) for y in first] + [
        (a, b, n) for start, end, n in ((first, free, 2), (first, blocked, 2), (free, third, 3))
        for a, b in zip(start, end, strict=True)]


def model(kernel, parents, bridges, sets, roots, s, tilt, weights, *, pairs=False):
    old, groups = rim.model(kernel, parents, bridges, sets, roots, s, tilt, faces=True)
    types = [tuple(row[0]["entrance"]) for row in sets]
    rates = {}
    for group, plan, items in zip(groups, bridges, sets, strict=True):
        arcs = {(tuple(path[0]), tuple(path[-1])): list(map(tuple, path[1:])) for _, path in plan["paths"]}
        bypasses = {}
        for centre, (base_key, h, window) in group.items():
            key = base_key
            kind, j = map(int, key.split(":"))
            ll, l, z, r, rr = [tuple(items[k]["site"]) for k in window]
            steps = face(z, tuple(items[window[2]]["parent"]), arcs[z, l]+arcs[l, ll],
                         arcs[z, r]+arcs[r, rr], kind-2, tuple(items[window[3]]["parent"]))
            terms = [(j, Q(1))]
            for a, b, n in steps:
                k = types.index((b[0], a[2]-b[2]))
                delta = b[2]-z[2]
                require(delta >= -2, "insufficient second weight")
                terms.append((k, s**n*tilt**delta*weights[k]/weights[j]))
            require(old[key] == tuple(terms[:5]), "inconsistent inner geometry")
            if pairs and kind == 3 and window[3] in group:
                other = window[3]
                require(j in (1, 2) and group[other][0].split(":")[:2] == ["3", str(3-j)]
                        and group[other][2][3] == centre and arcs[z, r] == [r], "unmatched open edge")
                a, b = steps[2][1], steps[3][1]
                c, = neighbours("H", a) & neighbours("H", b)
                bypasses[centre] = other, (steps[0][1], a, c, b)
                key += ":pair"
                group[centre] = key, h, window
            require(rates.setdefault(key, terms) == terms, "inconsistent resource geometry")
        for k, (other, bits) in bypasses.items():
            require(bypasses[other] == (k, bits[::-1]), "different bypasses of a paired edge")
    require(rates and {k.removesuffix(":pair") for k in rates} == old.keys(), "missing outer faces")
    return rates, groups


@lru_cache(maxsize=4)
def constraints(kind, s, ends=False, pair=0):
    resources, payments = zip(*exterior(kind-2, s, ends, pair), strict=True)
    rows = []
    for state in rim.interior(kind, s):
        active = [(j, n) for j, n in enumerate(state[5:]) if n]
        rhs = [sum(row[j]*n for j, n in active) for row in payments]
        rows.append((state[2], rhs))
    return resources, rows


def prices(kind, s, objective, ends=False, pair=0):
    """Only a proposal. Repair all 146 inequalities arithmetically per wiring."""
    import numpy as np
    res, rows = constraints(kind, s, ends, pair)
    matrix = -np.array([[v/a[0] for v in a] for a in res])
    result = []
    for mass, cost in rows:
        rhs = [-b/(mass*a[0]) for b, a in zip(cost, res, strict=True)]
        solution = rim.solve(list(map(float, objective)), matrix, rhs)
        require(solution.success, "exterior price search failed")
        tail = [max(0, round(v*rim.GRID)) for v in solution.x.tolist()[1:]]
        intercept = max(-((mass*sum(x*y for x, y in zip(a[1:], tail, strict=True))-b*rim.GRID)
                          // (mass*a[0])) for a, b in zip(res, cost, strict=True))
        result.append([max(0, intercept), *tail])
    return result


def check_prices(kind, s, table, ends=False, pair=0):
    resources, rows = constraints(kind, s, ends, pair)
    for (mass, cost), vector in zip(rows, table, strict=True):
        require(len(vector) == 9 and all(type(v) is int and v >= 0 for v in vector),
                "bad exterior price")
        require(all(mass*sum(x*y for x, y in zip(a, vector, strict=True)) >= b*rim.GRID
                    for a, b in zip(resources, cost, strict=True)), "insufficient exterior price")


def evaluate(kernel, parents, rest, s, q, tilt, anchor, rates, groups, tables, x, duals, coeff,
             *, auxiliary=None, inner_five=False, direct=False):
    """Check both sums. Direct mode returns the charges in probability units."""
    names = rim.envelopes(rates, groups, True)
    require(len(x) == 4 and all(type(v) is int and v > 0 for v in x) and 1 < anchor < tilt
            and set(tables) == set(rates) and set(names) == set(coeff), "bad outer weights")
    if inner_five:
        import site_inner_strip as strip
        exact = {key: strip.constraints(key, s, steps, tables[key], x) for key, steps in rates.items()}
    else:
        exact = {key: rim._constraints(key, s, steps, tables[key], x, True) for key, steps in rates.items()}
    result = []
    for rate in (tilt, anchor):
        if rate == anchor and auxiliary is not None:
            duals, coeff = auxiliary
            require(set(names) == set(coeff), "missing auxiliary envelope")
        if rate == tilt or auxiliary is not None:
            for name, key in names.items():
                line = coeff[name]
                require(len(line) == 5 and all(type(k) is int for k in line)
                        and rim._shortfall(exact[key], line) <= 0, "insufficient exterior envelope")
        rows = []
        for i, (row, law, window, dual, rem) in enumerate(zip(kernel, parents, groups, duals, rest, strict=True)):
            # Successor resources always use tilt. Only the centre uses rate.
            terms = rim.corner_terms(row, law, rate/q, tilt, s)
            pieces, known, _ = terms
            for k, (key, h, ids) in window.items():
                scale = (rate/q)**h*law.base[k]
                for u, amount in zip(ids, coeff[f"{key}:{i}:{k}"], strict=True):
                    pieces[u].append((((i, amount*scale/(x[i]*law.base[u])),),))
            charges = rim.reach_prices(terms, law, s, x, dual, i)
            if direct:
                require(not any(known) and not rem and anchor == q, "expected an empty H pricing skeleton")
                rows.append([(tilt/rate)**2*b*c/x[i] for b, c in zip(law.base, charges, strict=True)])
                continue
            require(rem >= 0, "negative residual")
            peak = max(a*b for a, b in zip(law.slopes(), charges, strict=True))
            bound = sum(a*b for a, b in zip(known, charges, strict=True))+rem*peak
            rows.append((tilt/rate)**2*bound/x[i])
        require(len(rows) == 4, "missing outer rows")
        result.append(rows)
    return result
