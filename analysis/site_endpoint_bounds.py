"""Local necessary conditions for transporting the two finite exit tests.

H: use reach from a specified parent to other parents to cap its raw mass.
T: count configurations by cardinality on two disjoint endpoint balls.
All probabilities and layer counts here are for the original finite mask.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, lcm

from site_induced_exit import CLUSTER_RULE, entrance_types, row_graph
from site_priced_exit import require
from site_strip_certify import SCALE


RULE = "endpoint-balls-v1"
GRID = 1 << 96


def graphs(family, record):
    cell, types = entrance_types(family, CLUSTER_RULE) if family == "T" else entrance_types(family)
    mask = [record["mask"][k] for k in ("radius", "bottom", "top")]
    for key, row in zip(types, record["rows"], strict=True):
        root, _, (vertices, edges, _) = row_graph(cell, types, key, *mask)
        require(row["entrance"] == list(key) and len(vertices) == row["vertices"], "wrong mask")
        adj = {v: set() for v in vertices}
        for u, v in edges:
            adj[u].add(v)
            adj[v].add(u)
        yield root, adj


def reach_caps(adj, root, parents, lower, weights, p, budget):
    """For each u solve sum_v w_v max(l_v,p^d(u,v) R(u)) <= budget.

    It suffices to include short paths. When reflection fixes the mask and
    root, start the search at both copies of u. Round the resulting cap up.
    """
    def mirror(v):
        o, x, y = v
        return o, root[0]-x-y-o, y

    symmetric = {mirror(v) for v in adj} == set(adj)
    remaining = budget-sum(a*b for a, b in zip(lower, weights, strict=True))
    require(remaining >= 0 and min(weights) > 0, "inconsistent row bounds")
    for k, u in enumerate(parents):
        dist = {u: 0}
        if symmetric:
            dist[mirror(u)] = 0
        queue = list(dist)
        for v in queue:
            if dist[v] < 10:
                for t in adj[v]:
                    if t not in dist:
                        dist[t] = dist[v]+1
                        queue.append(t)
        terms = []
        for v, m, w in zip(parents, lower, weights, strict=True):
            if v in dist:
                factor = p**dist[v]
                terms.append((m/factor, w*factor))
        bound = p if root == u else p*p
        cost, slope = remaining, Q()
        for start, extra in sorted(terms):
            if start >= bound:
                break
            cost += start*extra
            slope += extra
            bound = min(bound, cost/slope)
        require(bound >= lower[k], "propagated reach exceeds raw budget")
        yield -(-bound*GRID//1)


def h_bounds(record, tubes):
    p, q = Q(record["p"]), Q(record["q"])
    keys = [r["entrance"] for r in record["rows"]]
    weights = list(map(Q, record["factors"]))
    bounds = []
    for i, (row, (root, adj)) in enumerate(zip(record["rows"], graphs("H", record), strict=True)):
        items = [item for item in tubes["selectors"] if item["entrance"] == keys[i]]
        require(all(item["closed"] is None for item in items), "not an H reach event")
        lower = [Q(item["num"], SCALE) for item in items]
        base = [q**item["site"][2]*weights[keys.index(item["target"])]/weights[i] for item in items]
        bounds.append(list(reach_caps(adj, root, [tuple(t["parent"]) for t in items],
                                      lower, base, p, Q(row["weight_upper_num"], SCALE))))
    return bounds


@lru_cache(maxsize=256)
def local_counts(masks, n):
    """Open centre and a path to graph distance two; condition on the first layer."""
    counts = [0]*(2+len(masks)+n)
    for opened in range(1, 1 << len(masks)):
        choices = 0
        for i, mask in enumerate(masks):
            if opened >> i & 1:
                choices |= mask
        for j in range(1, n+1):
            counts[1+opened.bit_count()+j] += comb(n, j)-comb(n-choices.bit_count(), j)
    return tuple(counts)


def ball(adj, centre, closed):
    first = sorted(adj[centre]-{closed})
    seen = {centre, *first}
    second = sorted(set().union(*(adj[v] for v in first))-seen-{closed})
    masks = tuple(sorted(sum(1 << i for i, w in enumerate(second) if w in adj[v]) for v in first))
    return seen.union(second), local_counts(masks, len(second))


def convolution(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                result[i+j] += x*y
    return result


def selector_layers(adj, root, items, weights):
    """Upper counts for the full selectors (and hence for their tube residuals)."""
    groups = defaultdict(Q)
    for item, weight in zip(items, weights, strict=True):
        parent = tuple(item["parent"])
        closed = tuple(item["closed"]) if item["closed"] is not None else None
        require(closed not in (root, parent) and weight > 0, "invalid endpoint")
        a, left = ball(adj, root, closed)
        b, right = ball(adj, parent, closed)
        require(a.isdisjoint(b), "overlapping endpoint balls")
        groups[left, right, closed is not None] += weight
    n = len(adj)
    den = lcm(*(v.denominator for v in groups.values()))
    counts = [0]*(n+1)
    for (left, right, closed), weight in groups.items():
        pair = convolution(left, right)
        free = n-(len(pair)-1)-int(closed)
        require(free >= 0, "inconsistent endpoint size")
        factor = int(weight*den)
        for j, value in enumerate(convolution(pair, [comb(free, k) for k in range(free+1)])):
            counts[j] += factor*value
    return counts, den


def layer_cut(layers, p, bound):
    """Choose the likelihood cutoff by filling the highest layers at p."""
    counts, den = layers
    n = len(counts)-1
    target = bound.numerator*den*p.denominator**n
    a, b = p.numerator, p.denominator-p.numerator
    tail = 0
    for j in range(n, -1, -1):
        part = counts[j]*a**j*b**(n-j)
        if (tail+part)*bound.denominator >= target:
            require(part > 0 and bound > 0, "empty residual")
            return j, Q(target-tail*bound.denominator, part*bound.denominator)
        tail += part
    return 0, Q(1)


def layer_bound(layers, s, cutoff, portion):
    counts, den = layers
    n = len(counts)-1
    a, b = s.numerator, s.denominator-s.numerator
    tail = sum(counts[j]*a**j*b**(n-j) for j in range(cutoff+1, n+1))
    return (tail+portion*counts[cutoff]*a**cutoff*b**(n-cutoff))/(den*s.denominator**n)
