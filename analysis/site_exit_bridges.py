"""Short paths witnessing overlap between last-contact continuations.

An arc w -> z consists of an internal path u_z -> u_w between the
first parents and a path z -> w outside the mask avoiding N[u_w] except
for w. The basic comparison discounts first parents; the local and chain
comparisons also handle second parents. See the proof in Section 3 of
reports/site_crossover_certificate.md.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product

from site_induced_exit import neighbourhood
from site_strip_certify import adjacency


def paths(nbr, start, radius, allowed):
    """One shortest path per site up to a small fixed radius."""
    queue = [start]
    found = {start: (start,)}
    for u in queue:
        if len(found[u]) > radius:
            continue
        for v in sorted(neighbourhood(nbr, u)):
            if v not in found and allowed(v):
                found[v] = found[u] + (v,)
                queue.append(v)
    return found


def candidates(family, cell, root, vertices, first):
    """Generate bridges, including a check of the available path length."""
    nbr, inside = adjacency(cell), set(vertices)
    total = 4 if family == "H" else 2
    # A connection of length <= n arriving at z has at most n-dist(root,z)
    # edges left. The added external path must fit within this allowance
    # when appended to the suffix (the prefix is no longer needed).
    near = paths(nbr, root, total-1, lambda _: True)
    result = {}
    for w, x in sorted(first.items()):
        forbidden = neighbourhood(nbr, x)
        internal = paths(nbr, x, total-1, inside.__contains__)
        outside = paths(nbr, w, total-1, lambda v, bad=forbidden: v not in inside and v not in bad)
        for z, out in outside.items():
            if z == w or z not in first or (z in near and len(out) > len(near[z])):
                continue
            u = first[z]
            if u not in internal or len(internal[u]) + len(out) != total+2:
                continue
            result[w, z] = (internal[u][::-1], out[::-1])
    return result


def bridge_plan(family, cell, root, graph, selectors):
    """Deterministically choose stars on H or decreasing paths on T."""
    first = {z: u for z, u, closed, _ in selectors if closed is None}
    arcs = candidates(family, cell, root, graph[0], first)
    selected = []
    if family == "H":
        # Both colours will in turn serve as anchors. A same-colour
        # edge can always be omitted, even on a non-bipartite component.
        neighbours = defaultdict(set)
        for w, z in arcs:
            neighbours[w].add(z)
            neighbours[z].add(w)
        colour = {}
        for v in sorted(first):
            if v in colour:
                continue
            colour[v] = 0
            queue = [v]
            for u in queue:
                for t in sorted(neighbours[u]):
                    if t not in colour:
                        colour[t] = 1-colour[u]
                        queue.append(t)
        used = defaultdict(set)
        for (w, z), (inside, outside) in sorted(arcs.items()):
            sites = set(inside[1:] + outside[1:])
            if colour[w] != colour[z] and not sites & used[z]:
                selected.append((inside, outside))
                used[z].update(sites)
        anchors = [list(v) for v in sorted(first) if colour[v]]
    elif family == "T":
        # Out- and in-degree <= 1. Heights strictly decrease, so no cycle.
        outgoing, incoming = set(), set()
        for (w, z), pair in sorted(arcs.items()):
            if w[2] > z[2] and w not in outgoing and z not in incoming:
                selected.append(pair)
                outgoing.add(w)
                incoming.add(z)
        anchors = None
    else:
        raise ValueError("unknown family for exit overlap")
    return dict(anchors=anchors, paths=[[list(map(list, a)), list(map(list, b))]
                                       for a, b in selected])


def discounts(family, plan, p):
    """Fraction saved from the contribution of each first selector."""
    counts = defaultdict(int)
    for _, outside in plan["paths"]:
        counts[tuple(outside[0])] += 1
    if family == "H":
        return {z: (1-(1-p**4)**k)/2 for z, k in counts.items()}
    if family != "T" or any(k != 1 for k in counts.values()):
        raise ValueError("expected disjoint directed paths on T")
    return dict.fromkeys(counts, Fraction(p**2, 1+p))


def conditioned_pair(p, a, b, cross):
    """Lower expectation given an increasing event requiring one of two opens.

    a+b+cross is the unconditional mean of a nonnegative increasing
    payoff on disjoint paths. The two paths need their own distinct first
    sites. Optimize over the nonempty upper sets excluding the all-closed
    pattern. Requiring both opens cannot lower the expectation.
    """
    return min((a+b+cross)/(2*p-p*p), (a+cross)/p+b, a+(b+cross)/p)


def honeycomb_discounts(nbr, root, vertices, plan, p):
    """Use the first step towards the root and the first step of the suffix."""
    result = {}
    grouped = defaultdict(list)
    for a, b in plan["paths"]:
        grouped[tuple(b[0])].append((list(map(tuple, a)), list(map(tuple, b))))
    for z, arcs in grouped.items():
        u = arcs[0][0][0]
        before = (neighbourhood(nbr, u) & vertices) - {u}
        after = neighbourhood(nbr, z) - {z, u}
        if u == root or {a[1] for a, _ in arcs} != before:
            result[z] = (1-(1-p**4)**len(arcs))/2
        elif len(arcs) == 1:
            # The sole interior neighbour must already have been reached.
            result[z] = p**3/2
        else:
            if len(arcs) != 2 or {b[1] for _, b in arcs} != after:
                raise ValueError("incomplete honeycomb neighbour pair")
            i, j = (len(a)-1 for a, _ in arcs)
            r, s = p**(4-i), p**(4-j)
            both = conditioned_pair(p, r, s, -r*s)
            # With both anchors reached, the external success probability
            # is >= both; with just one reached it is >= r or >= s.
            cross = (both-r-s)*p**(i+j)
            result[z] = conditioned_pair(p, p**4, p**4, cross)/2
    return result


def local_discounts(family, cell, root, graph, selectors, plan, p):
    """Strengthen a bridge plan for distant targets. Return two selector maps."""
    nbr, vertices = adjacency(cell), set(graph[0])
    if family == "H":
        return honeycomb_discounts(nbr, root, vertices, plan, p), {}
    if family != "T":
        raise ValueError("unknown family for local overlap")
    first, second = discounts(family, plan, p), {}
    other = {z: u for z, u, closed, _ in selectors if closed is not None}
    plan.update(detours=[], alternate=[])
    for inside, outside in plan["paths"]:
        u, x = map(tuple, inside)
        z, w = map(tuple, outside)
        # If x is closed, w may still be a contact with parent u. In that
        # case z is forbidden in B_w. Go round z to the suffix's next site.
        if other.get(w) == u and z not in neighbourhood(nbr, root):
            remaining = neighbourhood(nbr, z) - neighbourhood(nbr, u) - {z}
            path = [w]
            while remaining:
                options = remaining & neighbourhood(nbr, path[-1])
                if len(options) != 1:
                    raise ValueError("invalid triangular detour")
                v = options.pop()
                remaining.remove(v)
                path.append(v)
            if len(path) != 4:
                raise ValueError("expected three possible next sites")
            plan["detours"].append([list(z), list(map(list, path))])
            first[z] = (p*p + (1-p)*p**3)/(1+p)
        # When u is closed and the second parent of z is reached, use
        # an interior connection to x entirely avoiding u. The directed
        # edge w -> z stays the same for either choice of parent.
        if z in other:
            via = paths(nbr, other[z], 3, lambda v, closed=u: v != closed and v in vertices)
            if x in via:
                plan["alternate"].append([list(z), list(map(list, via[x]))])
                second[z] = p**len(via[x])/(1+p)
    return first, second


def compulsory_laws(choices):
    """Minimal upper sets of the one or two compulsory first bits, plus their union."""
    if len(choices) > 2:
        raise ValueError("more than two honeycomb first steps")
    bits = frozenset(choices)
    return {bits} | {frozenset([v]) for v in bits}


def simultaneous_open(sites, law, p):
    """Probability of a conjunction conditional on at least one bit in law."""
    return p**len(sites) / (1-(1-p)**len(law) if sites & law else 1)


def component_rebate(one, extensions, before, after, p, credits=()):
    """E[1 - 1/min(3, size)] from the first two edges on either side.

    `one` and `extensions` give sufficient conjunctions for reaching
    a neighbour and then one more. The inner and resampled fields are
    independent, even at a site that occurs in both sets.
    """
    if not 1 <= len(one) <= 2:
        raise ValueError("expected a path or cycle of honeycomb contacts")

    def union(x, y):
        return x[0] | y[0], x[1] | y[1]

    def average(inside, outside):
        def prob(pair):
            return (simultaneous_open(pair[0], inside, p)
                    * simultaneous_open(pair[1], outside, p))
        both = prob(union(*one)) if len(one) == 2 else Fraction()
        some = sum(map(prob, one))-both
        two = both
        for i, extra in enumerate(extensions):
            if extra is not None:
                two += prob(extra)
                if len(one) == 2:
                    two -= prob(union(extra, one[1-i]))
        reserved = sum(k*simultaneous_open(one[i][0], inside, p) for i, k in credits)
        return some/2 + two/6 - reserved

    return min(average(a, b) for a, b in product(compulsory_laws(before), compulsory_laws(after)))


def honeycomb_chains(nbr, root, vertices, first, plan, p, single=None, gates=None,
                     *, joint=False, profiles=False):
    """Each component with a successful suffix has at least min(size,3) B events."""
    arcs = defaultdict(dict)
    for a, b in plan["paths"]:
        a, b = list(map(tuple, a)), list(map(tuple, b))
        arcs[b[0]][b[-1]] = a, b
    near = paths(nbr, root, 5, lambda _: True)
    discounts = {}
    if joint:
        plan["joint"] = []
    profiled = set()
    if profiles:
        from site_contact_profiles import honeycomb_paths
        plan["five"] = list(honeycomb_paths(nbr, root, vertices, arcs))
        profiled = {tuple(row[0]) for row in plan["five"]}
    for z, edges in arcs.items():
        u = first[z]
        one, extensions = [], []
        for w, (a, b) in edges.items():
            reverse = arcs.get(w, {}).get(z)
            if reverse != (a[::-1], b[::-1]):
                raise ValueError("need reversible honeycomb arcs")
            one.append((set(a)-{u}, set(b)-{z}))
            extra = None
            for y, (c, d) in arcs[w].items():
                if y == z:
                    continue
                if (extra is not None or (neighbourhood(nbr, first[y])-{y}) & set(b)
                        or (z in near and len(b)+len(d)-2 > len(near[z])-1)):
                    raise ValueError("inadmissible two-edge honeycomb route")
                extra = (set(a+c)-{u}, set(b+d)-{z})
            extensions.append(extra)
        before = ((neighbourhood(nbr, u) & vertices)-{u}) if u != root else set()
        after = neighbourhood(nbr, z)-{u, z}
        credits = []
        if joint and z not in profiled and len(one) == len(before) == 2 and root not in before:
            # Reserve a part of the marginal gain for *actual* simultaneous
            # reach, even without an open path along the rim. Keep the
            # residual payoff increasing for every exterior first-step law.
            lengths = sorted(len(a) for a, _ in one)
            for i, w in enumerate(edges):
                if lengths not in ([1, 3], [2, 2]) or len(one[i][0]) == 1:
                    continue
                a, b = one[i][1], one[1-i][1]
                available = min((simultaneous_open(a, law, p)
                                 - simultaneous_open(a | b, law, p))/2
                                for law in compulsory_laws(after))
                k = min(available, Fraction(1, 16 if lengths == [1, 3] else 24))
                if k > 0:
                    credits.append((i, k))
                    plan["joint"].append([list(z), list(w), str(k)])
        def rebate(left, right, one=one, extensions=extensions, credits=credits):
            return component_rebate(one, extensions, left, right, p, credits)

        discounts[z] = rebate(before, after)
        if single is not None:
            if len(after) != 2:
                raise ValueError("expected two honeycomb continuation sites")
            single[z] = min(rebate(before, {v}) for v in after)
        if gates is not None and len(before) == 2 and root not in before:
            # A path to u must first hit a vertex at distance two. The
            # two sets are disjoint because the honeycomb has no 4-cycle.
            left, right = [(neighbourhood(nbr, v) & vertices)-before-{u} for v in before]
            if left & right or max(len(left), len(right)) > 2:
                raise ValueError("invalid second honeycomb neighbourhood")
            if root not in left | right:
                both = min(rebate({a}, after) for a in before)
                one_out = min(rebate({a}, {b}) for a, b in product(before, after))
                gates[z] = max(len(left), len(right)), both, one_out
    return discounts, {}


@lru_cache(maxsize=128)
def connection_counts(edges):
    """Open-subset counts between vertices 0 and 1, both forced open."""
    if not 2 <= len(edges) <= 14:
        raise ValueError("unsupported local connection size")
    counts = [0]*(len(edges)-1)
    for free in range(1 << (len(edges)-2)):
        opened = (free << 2) | 3
        frontier = seen = 1
        while frontier and not seen & 2:
            bit = frontier & -frontier
            added = edges[bit.bit_length()-1] & opened & ~seen
            seen |= added
            frontier = (frontier ^ bit) | added
        if seen & 2:
            counts[free.bit_count()] += 1
    return tuple(counts)


def alternate_probability(nbr, vertices, start, end, closed, p):
    """Connect a reached second parent to the next first parent in the mask."""
    def allowed(v):
        return v != closed and v in vertices

    left = paths(nbr, start, 5, allowed)
    right = paths(nbr, end, 5, allowed)
    patch = {v for v in left.keys() & right.keys() if len(left[v])+len(right[v]) <= 7}
    if not {start, end} <= patch or start == end or closed in patch:
        raise ValueError("invalid alternate connection")
    order = [start, end, *sorted(patch-{start, end})]
    edges = tuple(sum(1 << i for i, t in enumerate(order) if t != v and t in neighbourhood(nbr, v))
                  for v in order)
    counts = connection_counts(edges)
    # Only start was forced open in the conditioning; pay for end here.
    return sum(c*p**(k+1)*(1-p)**(len(counts)-1-k) for k, c in enumerate(counts))


def triangular_chains(nbr, root, plan, p, *, joint=False):
    """Choose an initial segment of each upward route that fits the suffix budget."""
    arcs = {tuple(b[0]): (tuple(b[1]), tuple(a[1])) for a, b in plan["paths"]}
    detours = {tuple(z): list(map(tuple, route)) for z, route in plan["detours"]}
    alternate = {tuple(z): len(route) for z, route in plan["alternate"]}
    costs, selected = {}, {}
    first, second = {}, {}
    for z in sorted(arcs, key=lambda v: (-v[2], v)):
        w, _ = arcs[z]
        if w[2] <= z[2]:
            raise ValueError("cyclic triangular route")
        a, b = costs.get(w, (0, 0))
        direct = 1+a
        # A detour replaces one edge by at most three. The new selected
        # parent at w is then its second, so a second detour cannot follow.
        budget = max(direct, 2+b) if z in detours else direct
        x, y = z[1]-root[1], z[2]-root[2]
        if not joint and budget > max(abs(x), abs(x+y), abs(2*x+y)):
            continue
        costs[z] = budget, direct
        selected[z] = w
        first[z] = p*p + ((1-p)*p**3 if z in detours else 0)
        if z in alternate:
            second[z] = p**alternate[z]
    # At a direct extension the previous prefix must avoid the new
    # parent's neighbourhood. The original suffix already avoids N[C].
    for z in selected:
        prefix = {z}
        while z in selected:
            w, x = arcs[z]
            if prefix & (neighbourhood(nbr, x)-{w}):
                raise ValueError("triangular route crosses a later forbidden neighbourhood")
            prefix.update(detours.get(z, [w]))
            z = w
    plan["eligible"] = [list(z) for z in sorted(selected)]
    if joint:
        # A route that exceeds its initial distance allowance must have
        # opened every successor contact up to that step, independently
        # of the original suffix avoiding the explored neighbourhood.
        plan["overflow"] = []
        for start in sorted(selected):
            x, y = start[1]-root[1], start[2]-root[2]
            limit = max(abs(x), abs(x+y), abs(2*x+y))
            if costs[start][0] <= limit:
                continue
            z, length, k, can_detour = start, 0, 0, True
            while length <= limit:
                # Maximize the number of detours in every prefix: taking
                # the first available one only forbids the next position.
                uses_detour = can_detour and z in detours
                length += 2 if uses_detour else 1
                k += 1
                can_detour = not uses_detour
                z = selected[z]
            plan["overflow"].append([list(start), k])
    return first, second


def chain_discounts(family, cell, root, graph, entries, plan, p, single=None, *, local_paths=None,
                    joint=False, profiles=False):
    """Use short connected components on H or directed chains on T."""
    nbr = adjacency(cell)
    if profiles and (not joint or local_paths is None or single is None):
        raise ValueError("contact profiles require joint contacts and continuation rules")
    if family == "H":
        first = {z: u for z, u, c, _ in entries if c is None}
        return honeycomb_chains(nbr, root, set(graph[0]), first, plan, p, single, local_paths,
                                joint=joint, profiles=profiles)
    local_discounts(family, cell, root, graph, entries, plan, p)
    first, second = triangular_chains(nbr, root, plan, p, joint=joint)
    if local_paths is not None:
        vertices = set(graph[0])
        closed = {z: c for z, _, c, _ in entries if c is not None}
        if profiles:
            plan["fans"] = []
            available = {u for _, u, c, _ in entries if c is None}
            detours = {tuple(v) for v, _ in plan["detours"]}
        for site, route in plan["alternate"]:
            z = tuple(site)
            if z in second:
                prob = alternate_probability(nbr, vertices, tuple(route[0]), tuple(route[-1]),
                                             closed[z], p)
                if p*prob < second[z]:
                    raise ValueError("alternate patch omits a certified path")
                second[z] = p*prob
                if profiles and z in detours and len(route) == 4 and tuple(route[0]) in available:
                    u = closed[z]
                    if u != root and (neighbourhood(nbr, u) & vertices)-{u} == set(map(tuple, route)):
                        plan["fans"].append(list(z))
    return first, second


def continuation_rules(family, cell, entries, plan, discounts, single, p, index, weights,
                       *, local_paths=None):
    """Extra linear upper bounds on a terminal charge; see Section 3.10.

    A suffix that leaves z for the last time through y has type (y, z).
    Keep its actual height change and weight ratio, including when the two
    neighbours have the same type. Only first selectors receive these rules.
    """
    first = {z: u for z, u, c, _ in entries if c is None}
    nbr = adjacency(cell)
    detours = {tuple(z): list(map(tuple, path)) for z, path in plan.get("detours", ())}
    profiled = {tuple(row[0]) for row in plan.get("five", ())}
    rules = {}
    for z, delta in discounts.items():
        u = first[z]
        j = index[z[0], u[2]-z[2]]
        steps = neighbourhood(nbr, z)-neighbourhood(nbr, u)
        if family == "H":
            # Cost for the single-enabled-neighbour case; pay back a
            # fraction of the difference for double availability.
            gap = single[z]-delta
            slope = gap*(2-p)/p
            if len(steps) != 2 or slope < 0:
                raise ValueError("invalid honeycomb step law")
            if (not slope or slope > 1-single[z]) and z not in profiled and (
                    local_paths is None or z not in local_paths):
                continue
            args = 1-single[z]-slope, slope
            if local_paths is not None and z in local_paths:
                args = single[z], *local_paths[z]
            use = sorted(steps)
        elif family == "T" and z in detours:
            w, a, b, c = detours[z]
            if (w not in neighbourhood(nbr, u) or w not in neighbourhood(nbr, z)
                    or steps != {a, b, c} or len(steps) != 3):
                raise ValueError("invalid shared-parent continuation")
            args = ()
            use = b, c
            if local_paths is not None:
                # When both exits through b and c are possible, the
                # intersection can be charged in either direction.
                outer = []
                for y, other in ((b, c), (c, b)):
                    ring = neighbourhood(nbr, y)-neighbourhood(nbr, z)
                    common, = ring & neighbourhood(nbr, other)
                    far, = ring-neighbourhood(nbr, common)
                    if len(ring) != 3:
                        raise ValueError("invalid exterior pair")
                    k = index[far[0], y[2]-far[2]]
                    outer.append((k, far[2]-z[2], weights[k]/weights[j]))
                args = tuple(outer)
        else:
            continue
        children = []
        for y in use:
            k = index[y[0], z[2]-y[2]]
            children.append((k, y[2]-z[2], weights[k]/weights[j]))
        rules[z] = family, args, tuple(children)
    return rules


def continuation_cost(rule, p, tilt):
    """Coefficients on the current and two successor multipliers."""
    family, args, children = rule
    child = [p*tilt**dh*relative for _, dh, relative in children]
    if family == "H":
        base, slope = args
        return base, slope*child[0], slope*child[1]
    if family == "T":
        # w closed, or w open and a closed, or w,a open and b closed.
        # The latter two charges arise only when x was not reached.
        c = p*(1-p)**2
        return 1-p, c*child[0], c*(1+p)*child[1]
    raise ValueError("unknown continuation law")
