"""Average conditional H contact prices over a third path inside the mask.

The nine exterior prices are still checked separately for every wiring
of the old patch. Only the signed marginal envelope sees the average.
"""
from functools import lru_cache
from math import lcm

import site_rim_bound as rim
from site_contact_profiles import _partitions
from site_exit_replay import neighbours
from site_priced_exit import require


RULE = "inner-five-site-path-v1"
LINKS = {3: (10, 6, 8), 4: (10, 12, 14)}


def check_geometry(inside, root, plan):
    """Identify the old patch and verify all edges added to it."""
    paths = {(tuple(b[0]), tuple(b[-1])): list(map(tuple, a)) for a, b in plan["paths"]}
    for site, left, right, d, _ in plan["five"]:
        z = tuple(site)
        arms = []
        for w in (tuple(left), tuple(right)):
            extension, = [t for (u, v), t in paths.items() if u == w and v != z]
            arms.append(paths[z, w]+extension[1:])
        path = arms[0][:0:-1]+arms[1]
        n, _, _, ports = rim.patch_graph(d+2)
        patch = path.copy()
        for i in ((2, 5) if d == 1 else (1, 3, 5, 7)):
            u, = (neighbours("H", path[i]) & inside)-set(path)
            if d == 2 and i > 1:
                mid, = neighbours("H", patch[-1]) & neighbours("H", u) & inside
                patch.append(mid)
            patch.append(u)
        original = set(patch)
        links = LINKS[d+2]
        for i in links:
            u, = (neighbours("H", patch[i]) & inside)-original
            if len(patch) > n:
                mid, = neighbours("H", patch[-1]) & neighbours("H", u) & inside
                patch.append(mid)
            patch.append(u)
        sites = set(patch)
        require(len(sites) == len(patch) == n+5 and sites <= inside and root not in sites,
                "invalid five-site extension")
        remaining = (set(ports)-set(links)) | {n, n+1, n+3, n+4}
        for i, v in enumerate(patch):
            near = neighbours("H", v) & inside
            require(len(near-sites) <= int(i in remaining), "extra free edge in extension")
            if i >= n:
                expected = {patch[j] for j in range(n, n+5) if abs(i-j) == 1}
                if (i-n) % 2 == 0:
                    expected.add(patch[links[(i-n)//2]])
                require(near & sites == expected, "unaccounted edge in extension")


def signature(seed, others):
    """Canonical root block, followed by all nontrivial components."""
    return tuple(sorted(seed)), tuple(sorted(tuple(sorted(b)) for b in others if len(b) > 1))


@lru_cache(maxsize=2)
def wiring_counts(kind):
    """Recover the correspondence between old port partitions and histograms.

    A bit in a Python integer represents one assignment. Instead of
    constructing reach sets for all five contacts simultaneously, keep
    one reach set per vertex and propagate along edges and external cliques.
    """
    n, positions, edges, ports = rim.patch_graph(kind)
    full = (1 << (1 << n))-1
    flags = [full//(1+(1 << (1 << i))) << (1 << i) for i in range(n)]
    layers = [full]
    for bit in flags:
        layers = [(a & ~bit) | (b & bit) for a, b in zip([*layers, 0], [0, *layers], strict=True)]
    counts = {}
    for seed, *blocks in _partitions(((),), ports):
        if not seed:
            continue
        reached = [flags[i] if i in seed else 0 for i in range(n)]
        active = list(edges)+[b for b in blocks if len(b) > 1]
        while True:
            before = reached.copy()
            for block in active:
                live = 0
                for i in block:
                    live |= reached[i]
                for i in block:
                    reached[i] |= flags[i] & live
            if before == reached:
                break
        marginals = [reached[i] for i in positions]
        events = marginals+[reached[6] | reached[7] | reached[8] if kind == 3 else 0]
        joint = {4: marginals[2]}
        for j in (0, 1, 3, 4, 5):
            joint = {key+flag: x & y for key, x in joint.items()
                     for flag, y in ((0, ~events[j]), (1 << j, events[j])) if x & y}
        hist = marginals+[joint.get(h, 0) for h in rim.HITS]
        counts[signature(seed, blocks)] = tuple((i, j, amount) for i, v in enumerate(hist) if v
                                                for j, layer in enumerate(layers)
                                                if (amount := (v & layer).bit_count()))
    return counts


def project(partition, mask, links, n):
    """Eliminate the five new vertices, retaining the old ports and root."""
    allowed = set(range(n)) | {-1} | {n+i for i in range(5) if mask >> i & 1}
    pieces = [set(b) & allowed for b in partition]
    for j in range(5):
        if n+j not in allowed:
            continue
        new = {n+j}
        if not j % 2:
            new.add(links[j//2])
        if j and n+j-1 in allowed:
            new.add(n+j-1)
        rest = []
        for block in pieces:
            if new & block:
                new |= block
            else:
                rest.append(block)
        pieces = [*rest, new]
    seed, = [b for b in pieces if -1 in b]
    ports = set(range(n))
    return signature(seed & ports, [b & ports for b in pieces if b is not seed])


@lru_cache(maxsize=2)
def expansions(kind, s):
    n, _, _, ports = rim.patch_graph(kind)
    links = LINKS[kind]
    free = [i for i in ports if i not in links]+[n, n+1, n+3, n+4]
    a, b = s.numerator, s.denominator-s.numerator
    powers = [a**j*b**(n-j) for j in range(n+1)]
    profiles = rim.interior(kind, s)
    indices = {v: i for i, v in enumerate(profiles)}
    lookup = {}
    for key, hist in wiring_counts(kind).items():
        row = [0]*37
        for i, j, count in hist:
            row[i] += count*powers[j]
        lookup[key] = indices[tuple(row)]
    require(set(lookup.values()) == set(range(len(profiles))), "old profile mismatch")
    weights = [a**mask.bit_count()*b**(5-mask.bit_count()) for mask in range(32)]
    mixtures = set()
    for blocks in _partitions(((-1,),), free):
        if len(blocks[0]) == 1:
            continue
        row = {}
        for mask, weight in enumerate(weights):
            key = project(blocks, mask, links, n)
            if key[0]:
                i = lookup[key]
                row[i] = row.get(i, 0)+weight
        require(row and sum(row.values()) <= s.denominator**5, "invalid mixture")
        mixtures.add(tuple(sorted(row.items())))
    return profiles, tuple(sorted(mixtures))


@lru_cache(maxsize=6)
def averaged(kind, s, table):
    """Use unnormalised integers; both sides have the same omitted divisor."""
    profiles, mixtures = expansions(kind, s)
    require(len(table) == len(profiles), "missing conditional prices")
    rows = []
    for row in mixtures:
        mass = tuple(sum(w*profiles[i][j] for i, w in row) for j in range(5))
        weighted = [(w*profiles[i][2], table[i]) for i, w in row]
        fees = tuple(sum(w*v[j] for w, v in weighted) for j in range(9))
        rows.append((mass, fees))
    return tuple(rows)


def rows(key, s, table):
    return averaged(int(key[0]), s, tuple(map(tuple, table)))


def constraints(key, s, steps, table, x):
    v = [x[j]*a for j, a in steps]
    den = lcm(*(b.denominator for b in v))
    coeff = [int(b*den) for b in v]
    return [(tuple(k*den*rim.GRID for k in mass), sum(a*b for a, b in zip(fees, coeff, strict=True)))
            for mass, fees in rows(key, s, table)]
