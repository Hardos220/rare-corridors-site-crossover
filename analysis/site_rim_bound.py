"""Honeycomb exits: share a charge with all visible reached contacts.

There are two graphs here. The rim is the fixed graph of exterior arcs;
open arcs can be traversed even when the intervening parent was not reached.
The interior graph determines which contacts can collect a charge. See
Section 6.8 of reports/site_crossover_certificate.md.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import warnings

from site_contact_profiles import _partitions
from site_exit_replay import neighbours
from site_gate_bound import LAWS
from site_parent_relations import forms, inequality, selector_prices
from site_priced_exit import require


GRID = 10**10
HITS = tuple(j for j in range(64) if j & 4)
WORD_RULE = "five-bit-prices-v1"
FACE_RULE = "inner-hexagons-v1"


@lru_cache(maxsize=2)
def payments(words):
    """A symmetric decreasing payment, in units of 1/180 or 1/60."""
    unit = 180 if words else 60
    charges = {j: unit//j.bit_count() for j in range(32) if j & 4}
    if words:
        charges.update({13: 45, 22: 45, 23: 30, 29: 30, 31: 25})
    for j, charge in charges.items():
        require(charge == charges[int(f"{j:05b}"[::-1], 2)]
                and 0 < charge <= unit//j.bit_count()
                and all(charge >= charges[j | t] for t in (1, 2, 8, 16)), "bad word price")
    return unit, charges


@lru_cache(maxsize=2)
def check_cover(words=False):
    """An A at the centre pays at least one in the radius-four interval."""
    unit, charges = payments(words)
    for other in range(1 << 8):
        bits = 3 | (other & 15) << 2 | 1 << 6 | (other >> 4) << 7 | 3 << 11
        total = sum(charges[(bits >> i) & 31] for i in range(9) if bits & (4 << i))
        require(total >= unit, "insufficient multiplicity")


def windows(plan, items, root):
    """Check every possible four-arc extension, also at unprofiled corners."""
    check_cover()
    index = {tuple(t["site"]): k for k, t in enumerate(items)}
    parent = {z: tuple(items[k]["parent"]) for z, k in index.items()}
    require(len(index) == len(items), "multiple H parents")
    arcs = defaultdict(dict)
    for _, path in plan["paths"]:
        path = tuple(map(tuple, path))
        z, w = path[0], path[-1]
        require(w not in arcs[z] and z in index and w in index, "invalid rim incidence")
        arcs[z][w] = path
    dist = {root: 0}
    queue = [root]
    for v in queue:
        if dist[v] >= 12:
            break
        for u in neighbours("H", v):
            if u not in dist:
                dist[u] = dist[v]+1
                queue.append(u)
    nxt = {}
    for z in index:
        seen = {z}
        require(len(arcs[z]) <= 2, "branched rim")
        for w, path in arcs[z].items():
            require(arcs[w].get(z) == path[::-1], "irreversible rim")
            a, b, route = z, w, (z,)
            for length in range(1, 7):
                require(b not in seen, "short rim cycle")
                seen.add(b)
                route += arcs[a][b][1:]
                if length <= 4:
                    require(len(route)-1 <= min(12, dist.get(z, 13))
                            and not (set(route[:-1]) & (neighbours("H", parent[b]) | {parent[b]})),
                            "inadmissible continuation along rim")
                if length == 2:
                    nxt[z, w] = b
                others = set(arcs[b])-{a}
                if not others:
                    break
                a, b = b, others.pop()
    return {index[z]: tuple(index[v] for v in (nxt[z, l], l, z, r, nxt[z, r]))
            for site, left, right, _, _ in plan["five"]
            for z, l, r in [(tuple(site), tuple(left), tuple(right))]}


def patch_graph(kind):
    """The nine path sites, optionally with the adjacent inner faces."""
    require(kind in (1, 2, 3, 4), "bad H profile")
    extra = {3: 2, 4: 7}.get(kind, 0)
    d = kind-2 if extra else kind
    positions = 0, 4-d, 4, 8-d, 8
    edges = [(i, i+1) for i in range(8)]
    if extra:
        edges.extend((i, i+1) for i in range(9, 8+extra))
        edges.extend([(2, 9), (5, 10)] if d == 1 else [(i, i+8) for i in (1, 3, 5, 7)])
    ports = {3: [0, 1, 6, 8, 9, 10], 4: [0, 8, 9, 10, 12, 14, 15]}.get(
        kind, [i for i in range(9) if i not in positions[1:-1]])
    return 9+extra, positions, edges, ports


def check_faces(inside, root, plan):
    """Exhibit each patch as an induced graph with at most one edge per port."""
    arcs = defaultdict(dict)
    for path, outer in plan["paths"]:
        arcs[tuple(outer[0])][tuple(outer[-1])] = list(map(tuple, path))
    for site, left, right, d, _ in plan["five"]:
        z = tuple(site)
        arms = []
        for v in (tuple(left), tuple(right)):
            further, = [part for w, part in arcs[v].items() if w != z]
            arms.append(arcs[z][v]+further[1:])
        path = arms[0][::-1]+arms[1][1:]
        patch = list(path)
        for i in ((2, 5) if d == 1 else (1, 3, 5, 7)):
            u, = (neighbours("H", path[i]) & inside)-set(path)
            if d == 2 and i > 1:
                mid, = neighbours("H", u) & neighbours("H", patch[-1]) & inside
                patch.append(mid)
            patch.append(u)
        n, _, edges, ports = patch_graph(d+2)
        sites = set(patch)
        require(len(patch) == len(sites) == n and sites <= inside and root not in sites,
                "bad inner face")
        for i, u in enumerate(patch):
            near = neighbours("H", u) & inside
            expected = {patch[b if a == i else a] for a, b in edges if i in (a, b)}
            require(near & sites == expected and len(near-sites) <= int(i in ports),
                    "extra inner edge")


@lru_cache(maxsize=4)
def interior_counts(kind):
    """One bit per assignment; form the Hamming layers by polynomial multiplication."""
    n, positions, edges, ports = patch_graph(kind)
    all_bits = (1 << (1 << n))-1
    bits = [all_bits//((1 << (1 << i))+1) << (1 << i) for i in range(n)]
    layers = [all_bits]
    for bit in bits:
        layers = [(a & ~bit) | (b & bit) for a, b in zip([*layers, 0], [0, *layers], strict=True)]
    tables = set()
    for seed, *rest in _partitions(((),), ports):
        if not seed:
            continue
        live = [bits[i] if i in seed else 0 for i in range(n)]
        while True:
            old = live.copy()
            for i, j in edges:
                live[i] |= live[j] & bits[i]
                live[j] |= live[i] & bits[j]
            for block in rest:
                merged = 0
                for i in block:
                    merged |= live[i]
                for i in block:
                    live[i] |= merged & bits[i]
            if old == live:
                break
        # The central event is the only one needing a joint distribution.
        marginal = [live[i] for i in positions]
        extra = (live[6] | live[7] | live[8]) if positions[1] == 3 else 0
        joint = {4: live[4]}
        for flag, event in zip((1, 2, 8, 16, 32), (*marginal[:2], *marginal[3:], extra), strict=True):
            joint = {k | f: v & mask for k, v in joint.items()
                     for f, mask in ((0, ~event), (flag, event)) if v & mask}
        tables.add(tuple((i, j, count) for i, v in enumerate(
            marginal+[joint.get(k, 0) for k in HITS]) if v
            for j, layer in enumerate(layers) if (count := (v & layer).bit_count())))
    return tuple(sorted(tables))


def interior(d, p):
    a, b = p.numerator, p.denominator-p.numerator
    n = patch_graph(d)[0]
    powers = [a**k*b**(n-k) for k in range(n+1)]
    profiles = set()
    for hist in interior_counts(d):
        values = [0]*(5+len(HITS))
        for i, j, n in hist:
            values[i] += n*powers[j]
        require(values[2] == sum(values[5:]) > 0, "invalid central probability")
        profiles.add(tuple(values))
    return sorted(profiles)


def exterior(d, p, words=False):
    """Integrate the unconditioned remainder of each arm by open run length."""
    # The left arm uses l,t and two more bits. On the right v is either
    # the second rim bit, or an interior parent in the resampled field.
    a, b = p.numerator, p.denominator-p.numerator
    n = 8+int(d == 1)
    check_cover(words)
    unit, charges = payments(words)

    def run(prefix, count):
        if not all(prefix):
            return [(prefix.index(0), p.denominator**count)]
        return [(len(prefix)+k, a**k*b*p.denominator**(count-k-1)) for k in range(count)] + [
            (len(prefix)+count, a**count)]

    patterns = []
    for l, r, t, v in product(range(2), repeat=4):
        k = l+r+t+v
        w = a**k*b**(4-k)
        charge = [0]*len(HITS)
        for (i, left), (j, right) in product(run([l, t], 2), run([r] if d == 1 else [r, v], 4-d)):
            seen = 4 | int(i == 4) | 2*int(i >= 4-d) | 8*int(j >= d) | 16*int(j == 4)
            for ix, h in enumerate(HITS):
                charge[ix] += w*left*right*charges[h & seen]
        patterns.append((l, r, t, v, w*p.denominator**(n-4), charge))

    for f, g in LAWS[1:]:
        amounts, costs = [0]*5, [0]*len(HITS)
        for l, r, t, v, w, charge in patterns:
            x, y = l & (f >> (t+2*v)), r & (g >> (t+2*v))
            if not x | y:
                continue
            for i, val in enumerate((1, x, y, x*(1-t), y*(1-v))):
                amounts[i] += w*val
            restricted = (l & (f >> t)) | (r & (g >> t))
            for j, h in enumerate(HITS):
                if not h & 32 or restricted:
                    costs[j] += charge[j]
        for i in (3, 4):
            require(amounts[i] % b == 0, "incorrect closed marginal")
            amounts[i] = amounts[i]//b*p.denominator
        yield tuple(unit*x for x in amounts), tuple(costs)


@lru_cache(maxsize=6)
def laws(d, p, words=False):
    resources, charges = zip(*exterior(d-2 if d > 2 else d, p, words), strict=True)
    rows = []
    for state in interior(d, p):
        mass = state[:5]
        terms = [(i, n) for i, n in enumerate(state[5:]) if n]
        costs = tuple(sum(row[i]*n for i, n in terms) for row in charges)
        rows.append((mass, costs))
    return resources, rows


def solve(c, A, b, **kwargs):
    from scipy.optimize import linprog, OptimizeWarning
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*threads.*")
        return linprog(c, A, b, method="highs", options={"threads": 1}, **kwargs)


def prices(d, p, objective, words=False):
    """Propose four slopes per wiring. Raise the intercept on the integer grid."""
    import numpy as np
    resources, rows = laws(d, p, words)
    matrix = -np.array([[v/line[0] for v in line] for line in resources])
    result = []
    for mass, costs in rows:
        m = mass[2]
        target = [-v/(m*a[0]) for v, a in zip(costs, resources, strict=True)]
        solution = solve(list(map(float, objective)), matrix, target)
        require(solution.success, "wire price search failed")
        tail = [max(0, round(v*GRID)) for v in solution.x.tolist()[1:]]
        first = max(-((m*sum(x*y for x, y in zip(a[1:], tail, strict=True))-b*GRID)//(m*a[0]))
                    for a, b in zip(resources, costs, strict=True))
        result.append([max(0, first), *tail])
    return result


def check_prices(d, p, table, words=False):
    resources, rows = laws(d, p, words)
    for (mass, costs), vector in zip(rows, table, strict=True):
        require(len(vector) == 5 and all(type(x) is int and x >= 0 for x in vector),
                "invalid wiring price")
        require(all(mass[2]*sum(x*y for x, y in zip(a, vector, strict=True)) >= b*GRID
                    for a, b in zip(resources, costs, strict=True)), "insufficient wiring price")


def model(kernel, laws_by_row, bridges, tubes, roots, s, tilt, *, faces=False):
    rates, groups = {}, []
    for row, law, plan, root in zip(kernel, laws_by_row, bridges, roots, strict=True):
        window = windows(plan, tubes[len(groups)], root)
        table = {}
        entries = tuple(row)
        for k, l, r, d, side in law.five:
            j, h, rule = entries[k][:3]
            key = f"{d+2 if faces else d}:{j}"
            steps = ((j, Q(1)), *((idx, s**n*tilt**dh*w)
                     for n, edges in enumerate((rule[2][::1-2*side], law.branches[k]), 1)
                     for idx, dh, w in edges))
            require(rates.setdefault(key, steps) == steps and window[k][1:4] == (l, k, r),
                    "nonuniform rim type")
            table[k] = key, h, window[k]
        require(set(table) == set(window), "missing local profile")
        groups.append(table)
    return rates, groups


def _constraints(key, s, steps, table, x, words=False):
    """Integer right-hand sides shared only by contacts of the same type."""
    from math import lcm
    values = [x[j]*a for j, a in steps]
    den = lcm(*(v.denominator for v in values))
    v = [int(k*den) for k in values]
    _, rows = laws(int(key[0]), s, words)
    return [(tuple(a*den*GRID for a in mass), mass[2]*sum(w*a for w, a in zip(v, pr, strict=True)))
            for (mass, _), pr in zip(rows, table, strict=True)]


def _shortfall(rows, coeff):
    a, b, c, d, e = coeff
    return max(-((u*a+v*b+w*c+y*d+z*e-rhs)//w) for (u, v, w, y, z), rhs in rows)


def floor_intercept(key, s, steps, table, x, coeff):
    """Least integral increase of the central coefficient, in grid units."""
    return _shortfall(_constraints(key, s, steps, table, x), coeff)


def envelope_key(key, i, k, individual):
    return f"{key}:{i}:{k}" if individual else key


def envelopes(rates, groups, individual):
    """A coefficient vector may depend on the fixed entrance and contact."""
    if not individual:
        return {key: key for key in rates}
    return {envelope_key(key, i, k, True): key for i, group in enumerate(groups)
            for k, (key, _, _) in group.items()}


def corner_terms(row, law, ratio, tilt, s):
    # Retain the joint credits earned at the corners, including a credit
    # paid to a profiled neighbour. Remove only each profile's own term.
    pieces, known, switches = forms(row, law._replace(five=()), ratio, tilt, s)
    require(not switches, "unexpected H switch")
    for k, *_ in law.five:
        pieces[k].pop()
    return pieces, known, switches


def neighbours_of_parent(plan, items, root):
    """Two paths leaving a non-root parent through both possible inner neighbours."""
    index = {tuple(item["site"]): k for k, item in enumerate(items)}
    paths = defaultdict(list)
    for inner, outer in plan["paths"]:
        j = index[tuple(outer[0])]
        end = index[tuple(outer[-1])]
        require(inner[0] == items[j]["parent"] and inner[-1] == items[end]["parent"]
                and 2 <= len(inner) <= 4, "wrong inner path")
        paths[j].append((end, tuple(inner[1]), len(inner)-1))
    for k, arms in paths.items():
        u, z = tuple(items[k]["parent"]), tuple(items[k]["site"])
        if u == root or len(arms) != 2:
            continue
        (l, v, a), (r, w, b) = arms
        require(v != w and len({l, r, k}) == 3 and neighbours("H", u) == {v, w, z},
                "two paths must exhaust the inner neighbours")
        yield "neighbours", k, l, r, a, b


def reach_form(key, s):
    if key[0] != "neighbours":
        return inequality(key, s)
    _, k, l, r, a, b = key
    return ((k, -(1+s*s)), (l, s**(2-a)), (r, s**(2-b)))


def reach_prices(terms, law, s, x, dual, i):
    """Apply the two-neighbour inequalities before the common final clipping."""
    available = {key for key in law.relations if key[0] == "neighbours"}
    ordinary = []
    for item in dual:
        if item[0] != "neighbours":
            ordinary.append(item)
            continue
        key, amount = tuple(item[:-1]), item[-1]
        require(key in available and all(type(v) is int for v in item[1:]) and amount > 0,
                "bad two-neighbour multiplier")
        available.remove(key)
        for k, c in reach_form(key, s):
            terms[0][k].append((((i, amount*c/(x[i]*law.base[k])),),))
    return selector_prices(terms, law, s, x, ordinary)


def propose(kernel, parents, rest, s, q, tilt, rates, groups, tables, guess, *, cuts=None, words=False):
    """Propose shared or individual envelopes. All wirings are rechecked exactly."""
    import numpy as np
    from scipy.sparse import coo_matrix
    ratio = tilt/q
    # x, strict common slack, then the five signed coefficients of each type
    individual = cuts is not None
    names = envelopes(rates, groups, individual)
    bounds = [(.01, None)]*4+[(None, None)]+[(-2, 2)]*(5*len(names))
    pos = {name: 5+5*i for i, name in enumerate(names)}
    triplets, rhs, offsets = [], [], []
    constraints = {}
    for key, steps in rates.items():
        _, rows = laws(int(key[0]), s, words)
        matrix = np.zeros((len(rows), 9))
        for a, ((m, _), vector) in enumerate(zip(rows, tables[key], strict=True)):
            for (j, w), c in zip(steps, vector, strict=True):
                matrix[a, j] += float(w)*c/GRID
            matrix[a, 4:] = [-v/m[2] for v in m]
        constraints[key] = matrix

    def append(name, number):
        a = len(rhs)
        rhs.append(0.)
        triplets.extend((a, j if j < 4 else pos[name]+j-4, v)
                        for j, v in enumerate(constraints[names[name]][number]) if v)

    for name, key in names.items():
        selected = sorted(cuts.setdefault(name, set())) if individual else range(len(constraints[key]))
        for number in selected:
            append(name, number)
    for i, (row, law, window, rem) in enumerate(zip(kernel, parents, groups, rest, strict=True)):
        pieces, known, _ = corner_terms(row, law, ratio, tilt, s)
        peak = len(bounds)
        start, dual = peak+1, peak+1+len(row)
        bounds.extend([(0, None)]*(1+len(row)+len(law.relations)))
        offsets.append(dual)
        a = len(rhs)
        rhs.extend([0.]*(1+2*len(row)))
        triplets.extend([(a, i, -1.), (a, 4, 1.), (a, peak, float(rem))])
        for k, (cost, terms, slope) in enumerate(zip(known, pieces, law.slopes(), strict=True)):
            b = a+1+2*k
            triplets.extend([(a, start+k, float(cost)), (b, start+k, -1.),
                             (b+1, start+k, float(slope)), (b+1, peak, -1.)])
            for options in terms:
                choice = min(options, key=lambda v: sum(t*guess[j] for j, t in v))
                triplets.extend((b, j, float(t)) for j, t in choice)
        for k, (key, h, ids) in window.items():
            scale = ratio**h*law.base[k]
            col = pos[envelope_key(key, i, k, individual)]
            triplets.extend((a+1+2*t, col+j, float(scale/law.base[t])) for j, t in enumerate(ids))
        for j, rel in enumerate(law.relations):
            triplets.extend((a+1+2*k, dual+j, float(c/law.base[k])) for k, c in reach_form(rel, s))
    norm = np.zeros((1, len(bounds)))
    norm[0, :4] = 1
    # Keep the proposal small: start with previous cuts, then add at most
    # four violated rows per contact per pass. Even an early stop is safe
    # because the exact intercept below pays for all omitted rows.
    for _ in range(20):
        ii, jj, vv = zip(*triplets, strict=True)
        matrix = coo_matrix((vv, (ii, jj)), shape=(len(rhs), len(bounds))).tocsr()
        result = solve([0.]*4+[-1.]+[0.]*(len(bounds)-5), matrix, rhs,
                       bounds=bounds, A_eq=norm, b_eq=[4])
        require(result.success, "rim envelope search failed")
        if not individual:
            break
        count = len(rhs)
        for name, key in names.items():
            col = pos[name]
            errors = constraints[key] @ np.concatenate((result.x[:4], result.x[col:col+5]))
            for num in np.argpartition(errors, -4)[-4:]:
                if errors[num] > 1e-7 and num not in cuts[name]:
                    cuts[name].add(int(num))
                    append(name, num)
        if len(rhs) == count:
            break
    values = [round(v*GRID) for v in result.x.tolist()]
    x = values[:4]
    exact = {key: _constraints(key, s, rates[key], tables[key], x, words) for key in rates}
    coeff = {}
    for name, start in pos.items():
        line = values[start:start+5]
        line[2] = 0
        line[2] = _shortfall(exact[names[name]], line)
        coeff[name] = line
    duals = [[[*key, values[j+k]] for k, key in enumerate(law.relations) if values[j+k] > 0]
             for j, law in zip(offsets, parents, strict=True)]
    return x, duals, coeff


def priced_rows(kernel, parents, s, q, tilt, rates, groups, tables, x, duals, coeff, *,
                individual=False, words=False):
    """Check all conditional inequalities and return prices in the old base units."""
    names = envelopes(rates, groups, individual)
    require(len(x) == 4 and all(type(v) is int and v > 0 for v in x) and tilt > 1
            and set(tables) == set(rates) and set(names) == set(coeff), "bad rim parameters")
    exact = {}
    for key, steps in rates.items():
        check_prices(int(key[0]), s, tables[key], words)
        exact[key] = _constraints(key, s, steps, tables[key], x, words)
    for name, key in names.items():
        line = coeff[name]
        require(len(line) == 5 and all(type(k) is int for k in line)
                and _shortfall(exact[key], line) <= 0,
                "unpaid reach configuration")
    ratio = tilt/q
    rows = []
    for i, (row, law, window, dual) in enumerate(zip(kernel, parents, groups, duals, strict=True)):
        terms = corner_terms(row, law, ratio, tilt, s)
        pieces, known, _ = terms
        for k, (key, h, ids) in window.items():
            scale = ratio**h*law.base[k]
            for u, amount in zip(ids, coeff[envelope_key(key, i, k, individual)], strict=True):
                pieces[u].append((((i, amount*scale/(x[i]*law.base[u])),),))
        charges = reach_prices(terms, law, s, x, dual, i)
        rows.append((known, charges))
    require(len(rows) == 4, "missing rows")
    return rows


def evaluate(kernel, parents, rest, s, q, tilt, rates, groups, tables, x, duals, coeff, *,
             individual=False, words=False):
    prices = priced_rows(kernel, parents, s, q, tilt, rates, groups, tables, x, duals, coeff,
                         individual=individual, words=words)
    rows = []
    for i, ((known, charges), law, rem) in enumerate(zip(prices, parents, rest, strict=True)):
        require(rem >= 0, "negative residual")
        peak = max(a*b for a, b in zip(law.slopes(), charges, strict=True))
        rows.append((sum(a*b for a, b in zip(known, charges, strict=True))+rem*peak)/x[i])
    require(len(rows) == 4, "missing rows")
    return rows
