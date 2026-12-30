"""Finite conditional laws for sets of neighbouring site exit selectors.

The only free bits after conditioning are on the displayed paths or fan.
No planarity assumptions are made about connections through the complement.
See Sections 3.14 and 3.15 of reports/site_crossover_certificate.md.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm

from site_induced_exit import neighbourhood


def honeycomb_paths(nbr, root, vertices, arcs):
    """Select five consecutive contacts on a straight section of the boundary."""
    for z, adjacent in arcs.items():
        if len(adjacent) != 2 or any(len(arcs.get(w, ())) != 2 for w in adjacent):
            continue
        arms = []
        for w, (a, b) in adjacent.items():
            (c, d), = [pair for y, pair in arcs[w].items() if y != z]
            arms.append((len(a)-1, w, b[1], a+c[1:], b+d[1:]))
        left, right = sorted(arms)
        short = left[0]
        if (short not in (1, 2) or right[0] != 4-short
                or any(len(a) != 5 or len(b) != 5 for _, _, _, a, b in arms)):
            continue
        path = left[3][::-1]+right[3][1:]
        inside = set(path)
        if (root in inside or len(inside) != 9 or len(set(left[4]+right[4])) != 9
                or {left[2], right[2]} != neighbourhood(nbr, z)-{z, path[4]}):
            continue
        # The six ports have at most one edge into the fixed complement.
        # Allowing an unused port in a wiring is harmless.
        for i, u in enumerate(path):
            near = (neighbourhood(nbr, u) & vertices)-{u}
            if near & inside != {path[j] for j in (i-1, i+1) if 0 <= j <= 8}:
                break
            if len(near-inside) > int(i not in (4-short, 4, 8-short)):
                break
        else:
            yield [list(z), list(left[1]), list(right[1]), short, int(left[2] > right[2])]


def _partitions(blocks, sites):
    if not sites:
        yield blocks
        return
    first, *tail = sites
    for i, block in enumerate(blocks):
        yield from _partitions((*blocks[:i], block+(first,), *blocks[i+1:]), tail)
    yield from _partitions((*blocks, (first,)), tail)


@lru_cache(maxsize=2)
def honeycomb_counts(short):
    """Reach counts by open cardinality. One big-integer bit per occupation."""
    if short not in (1, 2):
        raise ValueError("invalid five-contact path")
    l, r = 4-short, 8-short
    ports = [i for i in range(9) if i not in (l, 4, r)]
    bits = [sum(1 << m for m in range(512) if m >> i & 1) for i in range(9)]
    layers = [sum(1 << m for m in range(512) if m.bit_count() == k) for k in range(10)]
    counts = set()
    # The first block belongs to the root. All others are components
    # outside the nine sites, contracted to cliques on their incident ports.
    for seed, *rest in _partitions(((),), ports):
        if not seed:
            continue
        reached = [b if i in seed else 0 for i, b in enumerate(bits)]
        while True:
            old = reached.copy()
            for i in range(8):
                reached[i] |= reached[i+1] & bits[i]
                reached[i+1] |= reached[i] & bits[i+1]
            for group in rest:
                hit = 0
                for i in group:
                    hit |= reached[i]
                for i in group:
                    reached[i] |= bits[i] & hit
            if reached == old:
                break
        z, a, b = reached[4], reached[l], reached[r]
        aa, bb = z & a & reached[0], z & b & reached[8]
        events = (z, a, b, z & a, z & b, z & a & b, aa, aa & b, bb, bb & a)
        counts.add(tuple(tuple((v & mask).bit_count() for mask in layers) for v in events))
    return tuple(sorted(counts))


def _maximum(masses, coeff):
    den = lcm(*(v.denominator for v in coeff))
    scaled = [int(c*den) for c in coeff]
    n, d = 0, 1
    for row in masses:
        value = sum(v*c for v, c in zip(row, scaled, strict=True))
        if value*d > n*row[0]:
            n, d = value, row[0]
    return Q(n, d*den)


@lru_cache(maxsize=128)
def _honeycomb_prices(short, s):
    a, b = s.numerator, s.denominator-s.numerator
    powers = [a**k*b**(9-k) for k in range(10)]
    masses = [tuple(sum(n*w for n, w in zip(c, powers, strict=True)) for c in profile)
              for profile in honeycomb_counts(short)]
    left, right = short*s**3/10, s**3/5
    empty = _maximum(masses, (0, left, right, 0, 0, 0, 0, 0, 0, 0))
    costs = []
    for x, y, both in ((1, s, s**3), (s, 1, s**3), (1/(2-s), 1/(2-s), s**3/(2-s))):
        l, r = x*s**(3-short), y*s**(short-1)
        costs.append(_maximum(masses, (
            1, left, right, -l/2, -r/2, both/3,
            -l*s**short/6, both*s**short/6, -r*s**(4-short)/6, both*s**(4-short)/6)))
    return left, right, empty, *costs


@lru_cache(maxsize=512)
def honeycomb_forms(short, s, penalties=(0, 0)):
    """Dual prices after subtracting penalties for the two availability masses."""
    left, right, empty, u, v, w = _honeycomb_prices(short, s)
    a, b = penalties
    u, v, w = u-a, v-b, w-(a+b)/(2-s)
    # Cover the three nonempty exterior availability laws and also the
    # unused part of the continuation bound. Only feasibility matters.
    cuts = {empty, u, v, w, (u+v-(2-s)*w)/s,
            ((2-s)*w-u)/(1-s), ((2-s)*w-v)/(1-s)}
    choices = set()
    for base in cuts:
        if base < empty:
            continue
        l, r = max(Q(), u-base), max(Q(), v-base)
        extra = max(Q(), (2-s)*(w-base)-l-r)
        choices.update([(base, l+extra, r), (base, l, r+extra)])
    return left, right, tuple(sorted(choices))


@lru_cache(maxsize=512)
def branch_forms(short, s):
    """H: a Harris covariance credit, or deletion of a reached parent.

    The two credits are used on disjoint first-bit patterns. They charge
    a remaining step only if cheaper than the single-neighbour mass.
    """
    ordinary = s**2*(1-s)**2/2
    contact = (1-s)*s**3*(Q(1, 2)-s**3/6)
    prices = []
    for a in (0, ordinary):
        for b in (0, contact if short == 1 else ordinary):
            left, right, options = honeycomb_forms(short, s, (a, b))
            prices.extend((*form, a, b) for form in options)
    return left, right, tuple(prices)


def branch_geometry(nbr, entries, plan, index, weights, five, fans):
    """Encode successor types directly from the recorded exterior paths."""
    def step(z, j, a, b):
        if b == a or b not in neighbourhood(nbr, a):
            raise ValueError("invalid second step")
        k = index[b[0], a[2]-b[2]]
        return k, b[2]-z[2], weights[k]/weights[j]

    result = {}
    arcs = {(tuple(b[0]), tuple(b[-1])): list(map(tuple, b)) for _, b in plan["paths"]}
    for k, l, r, length, side in five:
        z, u, _, target = entries[k]
        first, further = [], []
        for other, distance in ((l, 4-length), (r, length)):
            w, parent = entries[other][:2]
            path = arcs[z, w]
            y = path[1]
            blocked = parent if distance == 1 else path[2]
            g, = neighbourhood(nbr, y)-{z, y, blocked}
            if len(path) != 1+distance or blocked not in neighbourhood(nbr, y)-{z, y}:
                raise ValueError("invalid honeycomb arm")
            first.append(y)
            further.append(step(z, index[target], y, g))
        if (set(first) != neighbourhood(nbr, z)-{z, u} or side != int(first[0] > first[1])
                or any(t in first for t in (u, z))):
            raise ValueError("wrong honeycomb arm direction")
        result[k] = tuple(further)
    for k, _, adj in fans:
        z, v, _, target = entries[k]
        w = entries[adj][0]
        possible = neighbourhood(nbr, z)-neighbourhood(nbr, v)
        if len(possible) != 3 or w not in possible:
            raise ValueError("invalid triangular second-selector successor")
        y, t = sorted(possible-{w})
        if t not in neighbourhood(nbr, y):
            raise ValueError("expected adjacent remaining steps")
        further = []
        for a, b in ((y, t), (t, y)):
            ring = neighbourhood(nbr, a)-neighbourhood(nbr, z)
            common, = ring & neighbourhood(nbr, b)
            far, = ring-neighbourhood(nbr, common)
            if len(ring) != 3:
                raise ValueError("wrong triangular outer ring")
            further.append((step(z, index[target], z, a), step(z, index[target], a, far)))
        result[k] = tuple(further)
    return result


@lru_cache(maxsize=1)
def fan_slacks():
    """Check every wiring on the four neighbours of u in a triangular mask.

    Return the integer coefficients of s^k (1-s)^(6-k) in the slack, with
    the final factor for the closure of u divided out.
    """
    slacks = set()
    for source in range(1, 16):
        for chords in range(8):
            edges = [3, 6, 12]+[e for i, e in enumerate((5, 9, 10)) if chords >> i & 1]
            coeff = [0]*7
            for mask in range(16):
                reach = source & mask
                if not reach:
                    continue
                for _ in range(3):
                    for edge in edges:
                        if reach & edge:
                            reach |= mask & edge
                k = mask.bit_count()
                gap = (mask & 9).bit_count()-bool(reach & 9)
                joint = int(reach & 9 == 9)
                # s*gap + (1-s)*joint - s**2; raise to degree two.
                coeff[k] += joint
                coeff[k+1] += gap+joint
                coeff[k+2] += gap-1
            if min(coeff) < 0:
                raise ValueError("negative fan slack")
            slacks.add(tuple(coeff))
    return tuple(sorted(slacks))
