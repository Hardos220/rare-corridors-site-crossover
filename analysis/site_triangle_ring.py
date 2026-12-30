"""Unrestricted T continuations with a second path around the detour.

The finite-length comparison supplies an initial exponential bound. All
new terms are charged to the same unpruned selector probabilities, with
the second field independent of the explored cluster. See Sections 6.20–6.23 and 6.27
of reports/site_crossover_certificate.md.
"""
from fractions import Fraction as Q
from itertools import pairwise

from site_exit_replay import neighbours
from site_parent_relations import Switch, forms, search, selector_prices
from site_priced_exit import require

RULE = "triangular-outer-detour-v1"
PAIR_RULE = "triangular-outer-pair-v2"
JUMP_RULE = "triangular-two-contacts-v3"
READY_RULE = "triangular-reached-parents-v4"


def ring(z, path):
    """Five new bits around w,a,b,c; the original three successors are a,b,c."""
    w, a, b, c = path

    def near(v):
        return neighbours("T", v)

    def corner(i, j):
        other, = near(i) & near(j) - {z}
        return other

    g, h, k = corner(w, a), corner(a, b), corner(b, c)
    m, = near(a)-{z, w, b, g, h}
    n, = near(b)-{z, a, c, h, k}
    route = [w, g, m, h, n, k, c]
    require(len({z, *path, *route}) == 10 and all(y in near(x) for x, y in pairwise(route))
            and h in near(a) & near(b) and not set(route[1:-1]) & near(z),
            "invalid triangular outer path")
    return route[1:-1]


def check_routes(plan):
    """A later direct step may not run into the extended prefix."""
    arcs = {tuple(z): (tuple(w), tuple(u), tuple(x)) for (u, x), (z, w) in plan["paths"]}
    require(len(arcs) == len(plan["paths"]) and set(arcs) == set(map(tuple, plan["eligible"])),
            "expected complete triangular chains")
    origins = set()
    for point, vertices in plan["detours"]:
        z = tuple(point)
        path = list(map(tuple, vertices))
        w, u, _ = arcs[z]
        free = neighbours("T", z) - neighbours("T", u) - {u}
        require(path[0] == w and set(path[1:]) == free and z not in origins,
                "wrong three detour successors")
        origins.add(z)
        extra = set(ring(z, path))
        require(not extra & (neighbours("T", u) | {u}), "path meets the current parent")
        for y, t in (path[2:], path[2:][::-1]):
            outer = neighbours("T", y)-neighbours("T", z)-{z}
            common, = outer & neighbours("T", t)
            middle, = outer & neighbours("T", common)
            far, = outer-{middle, common}
            require(far in neighbours("T", middle) and not outer & (neighbours("T", u) | {u}),
                    "invalid three-site bypass")
        while w in arcs:
            nxt, _, other = arcs[w]
            require(nxt[2] > w[2] and not extra & ((neighbours("T", other) | {other}) - {nxt}),
                    "extended path hits a later exclusion")
            w = nxt
    require(origins == set(arcs), "missing triangular detour")


def jumps(plan, items, s):
    """Identify z -> w -> r chains. Index the new rule at the first selector of z."""
    arcs = {tuple(z): (tuple(w), tuple(u), tuple(x)) for (u, x), (z, w) in plan["paths"]}
    bypass = {tuple(z): list(map(tuple, path)) for z, path in plan["detours"]}
    paths = {tuple(z): list(map(tuple, line)) for z, line in plan["alternate"]}
    index = {(tuple(t["site"]), tuple(t["parent"])): i for i, t in enumerate(items)}
    result = {}
    for z, (w, u, x) in arcs.items():
        if w not in arcs:
            continue
        r, prev, y = arcs[w]
        _, a, b, _ = bypass[z]
        g, m, h, n, k = ring(z, bypass[z])
        require(x == prev and r in neighbours("T", g) and r not in neighbours("T", z)
                and w not in neighbours("T", y) | {y}
                and r not in {g, m, h, n, k} and items[index[r, x]]["closed"] == list(y)
                and items[index[r, y]]["closed"] is None, "invalid second contact")
        for parent in (x, y):
            require(not {z, a, b, g, m, h} & (neighbours("T", parent) | {parent}),
                    "jump hits a forbidden neighbour")
        # All new prefix sites belong to the already checked detour at z.
        # With x closed and u reached, opening the remaining path to y
        # guarantees that the second contact still has a reached parent.
        chance = Q()
        if w in paths:
            line = paths[w]
            require(line[0] == u and line[-1] == y and x not in line and 2 <= len(line) <= 4,
                    "invalid interior jump path")
            chance = s**(len(line)-1)
        result[index[z, u]] = chance
    return result


def discount(s):
    # Conditional on a closed, reach b over three other bits, or c
    # over five if b is also closed. With a open, b closed, three suffice.
    return s**3*(s+(1-s)*s**2)


def pair_options(group, relative, tilt, s):
    """Split the detour failures at the b bit. The far-only loss needs a closed middle."""
    _, _, (family, further, children), *_ = group
    require(family == "T" and len(children) == len(further) == 2, "wrong pair comparison")
    weight = relative*s*(1-s)
    failed = 1-s**3
    tail = s*failed+(1-s)*(s**3-s**5)
    for side in (0, 1):
        terms = []
        for i, (j, h, factor) in enumerate(children):
            cost = failed*(1-s*s if i == side else 1) + (tail if i == 1 else 0)
            terms.append((j, weight*cost*s*tilt**h*factor))
        j, h, factor = further[side]
        terms.append((j, weight*failed*s**4*(1-s)*tilt**h*factor))
        yield tuple(terms)


def closed_options(group, s, tilt, chance):
    """Costs at z when w is closed, averaging over the two possible parents of r."""
    j, _, (_, _, children), *_ = group
    ready = s+(1-s)*chance
    base = (1-s)*(1-ready*s**2)
    # If a is closed only b and c can supply the suffix. Given a open
    # the short bypass needs two bits, otherwise the longer one needs five.
    scale = (1-s)**2*ready*(s**2-s**5)
    yield ((j, base+scale),)
    yield ((j, base), *((k, scale*s*tilt**h*v) for k, h, v in children))


def readiness(groups, law, start, k, ratio, s, chance, closed, fees):
    """Extra payments for the two possible causes of a reached parent at r.

    The switch amounts are in units of the *starting* contact's multiplier.
    The last group of inequalities bounds the joint event at w from below.
    The LP only sees a trial ceiling; repair it at the returned weights.
    """
    j, h = groups[start][:2]
    amount = ratio**h*law.base[start]
    savings = [((j, 1-s), *((i, -a) for i, a in line)) for line in closed]
    first = ("ready", start, k, 0)
    switches = {first: Switch(tuple(tuple((i, a*(1-chance)) for i, a in line)
                                    for line in savings),
                            [(start, -amount*(1-s)), (k, amount)])}
    fan = [(v, y) for it, v, y in law.fans if it == k]
    if not fan:
        return switches, None
    (_, y), = fan
    signed, = [terms for it, d, credit, terms in law.joint if it == k and d == 3 and credit is None]
    (_, a), (_, b), (middle, c), (_, d) = signed
    require((a, b, c, d) == (1, 1, -1, 1) and signed[0][0] == k and signed[1][0] == y
            and chance == s**3, "inconsistent middle-contact fan")
    # J >= e + M(y) - M(x) + e_r - (1-s)(M(u)+M(y)-s M(x)).
    shift = [(i, -amount*sign) for i, sign in signed]
    shift.extend((i, amount*coef) for i, coef in (
        (start, 1-s), (y, 1-s), (middle, -s*(1-s)), (k, chance)))
    second = ("rejoin", start, k, 0)
    # The fee forms already include amount/base[k]. Use just the cheapest
    # at unit multipliers for the proposal. Check the minimum at x below.
    penalties = [tuple((i, a*s*law.base[k]/amount) for i, a in line) for line in fees]
    proposal = min(penalties, key=lambda line: sum(a for _, a in line))
    switches[second] = Switch(tuple(line+proposal for line in savings), shift)
    return switches, (second, savings, penalties)


def modified_terms(row, law, ratio, tilt, anchor, s, *, pair=False, jump=None, joint=None):
    """Drop the length charge and reduce only the first parent's failed detour."""
    pieces, known, switches = forms(row, law._replace(overflow=()), ratio, tilt, s)
    require(len(set(law.shared.values())) == len(law.shared), "repeated successor")
    groups = tuple(row)
    require(jump is None or (pair and jump.keys() <= law.shared.keys()), "unknown jump selector")
    for start, k in law.shared.items():
        # In T the only nontrivial minimum on a secondary selector is
        # the extra term from the preceding first selector. Check this.
        index, = [j for j, forms_ in enumerate(pieces[k]) if len(forms_) > 1]
        pieces[k][index] = tuple(tuple((j, v*(1-discount(s))) for j, v in option)
                                 for option in pieces[k][index])
        if pair:
            relative = ratio**groups[start][1]*law.base[start]/law.base[k]
            pieces[k][index] += tuple(pair_options(groups[start], relative, tilt, s))
        if jump is not None and start in jump:
            chance = jump[start]
            factor = ratio**groups[start][1]
            closed = list(closed_options(groups[start], s, tilt, chance))
            if joint is not None:
                extra, cap = readiness(groups, law, start, k, ratio, s, chance,
                                       closed_options(groups[start], s, tilt, Q(1)), pieces[k][index])
                switches.update(extra)
                if cap is not None:
                    joint.append(cap)
            pieces[start].append(tuple(((groups[start][0], -factor*(1-s)), *(
                (j, factor*c) for j, c in option)) for option in closed))
            pieces[k][index] = tuple(tuple((j, v*(1-s*chance)) for j, v in option)
                                     for option in pieces[k][index])
    # All resources are at most two steps away, each of height at least -2.
    penalties = [(j, ratio**h*((tilt/anchor)**max(0, 4-h)-1)) for j, h, *_ in row]
    return pieces, known, switches, penalties


def joint_prices(row, law, terms, s, ratio, tilt, x, dual, caps, repair):
    """Apply signed corrections to the same clipped charges as the independent checker."""
    def cost(form):
        return sum(x[j]*v for j, v in form)

    limits = {key: int(max(map(cost, rebate))+min(map(cost, fee))) for key, rebate, fee in caps}
    baseline, changes, kept = [], [], []
    used = set()
    for entry in dual:
        key, value = tuple(entry[:-1]), entry[-1]
        if key[0] in ("ready", "rejoin"):
            rule = terms[2][key]
            limit = limits[key] if key in limits else rule.limit(x, {})
            if repair:
                value = min(value, limit)
                if value <= 0:
                    continue
            require(key not in used and len(entry) == 5 and all(type(t) is int for t in entry[1:])
                    and 0 < value <= limit, "invalid joint jump amount")
            used.add(key)
            changes.extend((i, a*value/law.base[i]) for i, a in rule.shift)
        else:
            baseline.append(entry)
        kept.append([*key, value])
    old = forms(row, law, ratio, tilt, s)
    prices = selector_prices(old, law, s, x, baseline)
    for i, (before, after) in enumerate(zip(old[0], terms[0], strict=True)):
        prices[i] += sum(min(map(cost, opts)) for opts in after)-sum(min(map(cost, opts)) for opts in before)
    for i, value in changes:
        prices[i] += value
    return [max(Q(), a) for a in prices], kept


def witness(q, kernel, rest, ratio, s, parents, anchor, saved=None, *, pair=True, jumps_by_row=None,
            joint=False):
    """Use the selector LP only for proposals. The surcharge is paid after clipping."""
    tilt = q*ratio
    require(1 < anchor <= tilt and 0 < s < Q(1, 2), "wrong triangular anchor")
    if saved is not None:
        joint = saved["ring_rule"] == READY_RULE
        pair = joint or saved["ring_rule"] in (PAIR_RULE, JUMP_RULE)
        if not joint and saved["ring_rule"] != JUMP_RULE:
            jumps_by_row = None
    require(not joint or (pair and jumps_by_row is not None), "joint jumps require second contacts")
    version = READY_RULE if joint else JUMP_RULE if jumps_by_row is not None else PAIR_RULE if pair else RULE
    if jumps_by_row is None:
        jumps_by_row = [None]*4
    limits = [[] if joint else None for _ in kernel]
    data = [modified_terms(row, law, ratio, tilt, anchor, s, pair=pair, jump=jump, joint=caps)
            for row, law, jump, caps in zip(kernel, parents, jumps_by_row, limits, strict=True)]
    if saved is None:
        proposal = []
        for pieces, known, switches, penalty in data:
            terms = [[*terms, ((fee,),)] for terms, fee in zip(pieces, penalty, strict=True)]
            proposal.append((terms, known, switches))
        solution = search(proposal, parents, rest, s)
        if solution is None:
            return None
        x, duals = solution
    else:
        x, duals = saved["multiplier"], saved["parent_dual"]
    require(len(data) == len(x) == 4 and all(type(v) is int and v > 0 for v in x),
            "missing triangular weights")
    rows, checked = [], []
    for i, (terms, law, rem, dual) in enumerate(zip(data, parents, rest, duals, strict=True)):
        if joint:
            prices, actual = joint_prices(kernel[i], law, terms, s, ratio, tilt, x, dual, limits[i], saved is None)
            checked.append(actual)
        else:
            prices = selector_prices(terms[:3], law, s, x, dual)
            checked.append(dual)
        charged = [a+v*x[j] for a, (j, v) in zip(prices, terms[3], strict=True)]
        require(rem >= 0 and min(charged) >= 0, "bad triangular remainder")
        peak = max(a*b for a, b in zip(charged, law.slopes(), strict=True))
        known = sum(a*b for a, b in zip(charged, terms[1], strict=True))
        rows.append((known+rem*peak)/x[i])
    result = {"tilt": str(tilt), "ratio": str(ratio), "multiplier": x, "parent_dual": checked,
              "row_upper": list(map(str, rows)), "ring_rule": version, "anchor": str(anchor)}
    require(saved is None or (result == saved and max(rows) < 1), "invalid triangular ring witness")
    return result if max(rows) < 1 else None


def separate(q, kernel, rest, s, parents, anchor, target, saved=None, *, jumps_by_row=None, joint=False):
    """Smallest tilt on the rational grid whose cube exceeds the H factor."""
    unit = 10**7
    lo, hi = 0, 2*unit
    require(1 < target < (2*q)**3 and 1 < anchor < 2*q, "invalid T search interval")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if (q*mid/unit)**3 > target:
            hi = mid
        else:
            lo = mid
    ratio = Q(hi, unit)
    return witness(q, kernel, rest, ratio, s, parents, min(q*ratio, anchor), saved,
                    jumps_by_row=jumps_by_row, joint=joint)


def strengthen(q, kernel, rest, s, parents, anchor, jumps_by_row, targets=(), *, saved=None):
    """Each strict comparison at the same occupation supplies the next initial bound."""
    stages = []
    if saved is not None:
        require(not targets and isinstance(saved, list) and saved, "missing T stages")
    for step in targets if saved is None else saved:
        if saved is None:
            proof = separate(q, kernel, rest, s, parents, anchor, step, jumps_by_row=jumps_by_row, joint=True)
            if proof is None:
                return None
        else:
            require(step["ring_rule"] == READY_RULE, "wrong intermediate T rule")
            proof = witness(q, kernel, rest, Q(step["ratio"]), s, parents, anchor, step,
                            jumps_by_row=jumps_by_row, joint=True)
        require(Q(proof["tilt"]) > anchor, "non-increasing T stages")
        anchor = Q(proof["tilt"])
        stages.append(proof)
    return anchor, stages
