"""Standard-library check of the five-contact sharing and conditional prices.

Enumerate all the bits explicitly. This file does not import the primary
rim calculation, the optimization code, or a numerical library.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
import json
from pathlib import Path
import sys

import site_certificate_crosscheck as base
from site_gate_crosscheck import verify_bracket


def partitions(rest):
    if not rest:
        yield ()
        return
    first = 1 << rest[-1]
    for blocks in partitions(rest[:-1]):
        yield (*blocks, first)
        for j, part in enumerate(blocks):
            yield (*blocks[:j], part | first, *blocks[j+1:])


@lru_cache(maxsize=4)
def core_profiles(d, s):
    """Flood each assignment in the path with the fixed port connections."""
    assert d in (1, 2)
    positions = (0, 4-d, 4, 8-d, 8)
    ports = [i for i in range(9) if i not in positions[1:4]]

    a, b = s.numerator, s.denominator-s.numerator
    probs = [a**j*b**(9-j) for j in range(10)]
    states = {}
    for blocks in partitions([9, *ports]):
        source, = [v-512 for v in blocks if v >= 512]
        if not source:
            continue
        cliques = [v for v in blocks if v < 512 and v.bit_count() > 1]
        hist = [0]*64
        for opened in range(512):
            live = opened & source
            if not live:
                continue
            while True:
                old = live
                live |= opened & ((live << 1) | (live >> 1))
                for part in cliques:
                    if live & part:
                        live |= opened & part
                if live == old:
                    break
            tag = sum(((live >> v) & 1) << i for i, v in enumerate(positions))
            if d == 1 and live & 448:
                tag += 32
            hist[tag] += probs[opened.bit_count()]
        marginals = [sum(w for i, w in enumerate(hist) if i >> j & 1) for j in range(5)]
        assert marginals[2] > 0
        states[source, tuple(sorted(cliques))] = tuple(marginals+[w for i, w in enumerate(hist) if i & 4])
    return states


def inner_path(d):
    # Each new vertex has either one edge to the original path or none.
    if d == 1:
        return (2, 5), (0, 1, 6, 8)
    assert d == 2
    return (1, None, 3, None, 5, None, 7), (0, 8)


def check_inner_geometry(d, path, root, inside):
    """Follow the new path from one end using only actual lattice neighbours."""
    links, outer = inner_path(d)
    original = set(path)
    assert len(path) == len(original) == 9
    extra = []
    for i, port in enumerate(links):
        if port is not None:
            u, = (base.neighbours("H", path[port]) & inside)-original
            extra.append(u)
        else:
            future, = (base.neighbours("H", path[links[i+1]]) & inside)-original
            middle, = base.neighbours("H", future) & base.neighbours("H", extra[-1]) & inside
            extra.append(middle)
    patch = original.union(extra)
    assert len(patch) == 9+len(extra) and root not in patch and patch <= inside
    for i, u in enumerate(path):
        near = base.neighbours("H", u) & inside
        assert len(near-patch) <= int(i in outer)
    for i, u in enumerate(extra):
        near = base.neighbours("H", u) & inside
        assert near & original == ({path[links[i]]} if links[i] is not None else set())
        assert near & set(extra) == {v for j, v in enumerate(extra) if abs(i-j) == 1}
        assert len(near-patch) <= int(i in (0, len(extra)-1) or links[i] is None)


def reduce_ports(blocks, opened, links):
    """Contract the open runs of new sites before flooding the nine old sites."""
    components = list(blocks)
    for i, port in enumerate(links):
        site = 1 << (9+i)
        if not opened & site:
            continue
        merged = site
        if port is not None:
            merged |= 1 << port
        if i and (site >> 1) & opened:
            merged |= site >> 1
        others = []
        for old in components:
            if old & merged:
                merged |= old
            else:
                others.append(old)
        components = [*others, merged]
    root = 1 << 16
    seed, = [v & 511 for v in components if v & root]
    isolated = [v & 511 for v in components if not v & root and (v & 511).bit_count() > 1]
    return seed, tuple(sorted(isolated))


@lru_cache(maxsize=4)
def profiles(kind, s):
    if kind <= 2:
        return sorted(set(core_profiles(kind, s).values()))
    d = kind-2
    core = core_profiles(d, s)
    links, outer = inner_path(d)
    n = len(links)
    free = [9+j for j in range(n) if j in (0, n-1) or links[j] is None]
    a, b = s.numerator, s.denominator-s.numerator
    powers = [a**i*b**(n-i) for i in range(n+1)]
    states = set()
    for blocks in partitions([16, *outer, *free]):
        weights = defaultdict(int)
        for subset in range(1 << n):
            opened = subset << 9
            keep = opened | 511 | (1 << 16)
            key = reduce_ports((block & keep for block in blocks), opened, links)
            if key[0]:
                weights[key] += powers[subset.bit_count()]
        if weights:
            total = [0]*37
            for key, value in weights.items():
                for j, amount in enumerate(core[key]):
                    total[j] += value*amount
            assert total[2] > 0
            states.add(tuple(total))
    return sorted(states)


def charge_unit(bits, words):
    if not words:
        return 60//sum(bits)
    if all(bits):
        return 25
    for pattern in (bits, bits[::-1]):
        if tuple(pattern) == (0, 1, 1, 0, 1):
            return 45
        if tuple(pattern) == (1, 0, 1, 1, 1):
            return 30
    return 180//sum(bits)


@lru_cache(maxsize=4)
def patterns(d, s, words=False):
    """Use all 256 or 512 exterior configurations for each nonzero law."""
    n = 8+(d == 1)
    a, b = s.numerator, s.denominator-s.numerator
    functions = [z for z in range(16) if all(z >> i & 1 <= z >> (i | j) & 1
                 for i in range(4) for j in (1, 2))]
    data = []
    for mask in range(1 << n):
        p = a**mask.bit_count()*b**(n-mask.bit_count())
        left, right = mask & 15, (mask >> 4) & 15
        seen = 4
        if left == 15:
            seen |= 1
        if left >> d == (1 << (4-d))-1:
            seen |= 2
        if right % (1 << d) == (1 << d)-1:
            seen |= 8
        if right == 15:
            seen |= 16
        l, r, t, v = [(mask >> j) & 1 for j in (3, 4, 2, 8 if d == 1 else 5)]
        data.append((p, l, r, t, v, [p*charge_unit(tuple((seen & j) >> k & 1 for k in range(5)), words)
                                    for j in range(32) if j & 4]))
    rows = []
    for f, g in product(functions, repeat=2):
        if f == g == 0:
            continue
        hit = left = right = plain_left = plain_right = 0
        cost = [0]*32
        for prob, l, r, t, v, charge in data:
            x, y = l & (f >> (t+2*v)), r & (g >> (t+2*v))
            if not (x or y):
                continue
            hit += prob
            left += x*prob
            right += y*prob
            if not t:
                plain_left += x*prob
            if not v:
                plain_right += y*prob
            clear = l & (f >> t) or r & (g >> t)
            for j, w in enumerate(charge):
                cost[j] += w
                if clear:
                    cost[j+16] += w
        assert plain_left % b == plain_right % b == 0
        resources = (hit, left, right, plain_left//b*s.denominator, plain_right//b*s.denominator)
        rows.append((tuple((180 if words else 60)*k for k in resources), tuple(cost)))
    assert len(rows) == 35
    return rows


def price_checks(d, s, vector, table, words=False):
    """Check the local probabilities once, returning every required payment."""
    checks = []
    for row, price in zip(profiles(d, s), table, strict=True):
        assert len(price) == 5 and all(type(v) is int and v >= 0 for v in price)
        active = [(j, w) for j, w in enumerate(row[5:]) if w]
        for res, amounts in patterns(d-2 if d > 2 else d, s, words):
            cost = sum(amounts[j]*w for j, w in active)
            assert cost*10**10 <= row[2]*sum(x*y for x, y in zip(price, res, strict=True))
        checks.append((row[:5], row[2]*sum(x*y for x, y in zip(vector, price, strict=True))))
    return checks


def verify_envelope(checks, envelope):
    assert len(envelope) == 5 and all(type(k) is int for k in envelope)
    for mass, payment in checks:
        value = sum(x*y for x, y in zip(mass, envelope, strict=True))
        assert value*10**10 >= payment


def verify_prices(d, s, vector, envelope, table):
    verify_envelope(price_checks(d, s, vector, table), envelope)


@lru_cache(maxsize=2)
def multiplicities(words=False):
    # Include the four outer bits as free choices as well.
    unit = 180 if words else 60
    for b in product((0, 1), repeat=5):
        if b[2]:
            value = charge_unit(b, words)
            assert charge_unit(b[::-1], words) == value <= unit//sum(b)
            assert all(charge_unit((*b[:j], 1, *b[j+1:]), words) <= value for j in range(5))
    for other in product((0, 1), repeat=12):
        word = (*other[:6], 1, *other[6:])
        paid = sum(charge_unit(word[i-2:i+3], words) for i in range(2, 11) if word[i])
        assert paid >= unit


def paths(plan, parent, root):
    multiplicities()
    arcs = defaultdict(dict)
    for _, sites in plan["paths"]:
        z, *others = map(tuple, sites)
        assert others[-1] not in arcs[z]
        arcs[z][others[-1]] = others
    ball = [{root}]
    for _ in range(12):
        ball.append(ball[-1].union(*(base.neighbours("H", t) for t in ball[-1])))

    def visit(route, taken):
        z = route[-1]
        if len(route) > 1:
            assert set(arcs[z]) & set(route) == {route[-2]}
            if len(route) <= 5:
                assert 1 <= len(taken) <= 12 and route[0] not in ball[len(taken)-1]
                assert not (set([route[0], *taken[:-1]]) & (base.neighbours("H", parent[z]) | {parent[z]}))
        if len(route) < 7:
            for w, seq in arcs[z].items():
                if w not in route:
                    visit((*route, w), taken+seq)

    for z in parent:
        assert len(arcs[z]) <= 2
        visit((z,), [])
        # All 13 positions on the radius-six path must be distinct.
        seen, last = {z}, {z}
        for k in range(6):
            nxt = [w for pos in last for w in arcs[pos] if w not in seen]
            assert len(nxt) == len(set(nxt))
            if k:
                assert all(len(set(arcs[pos]) & seen) == 1 for pos in last)
            seen.update(nxt)
            last = set(nxt)
    return arcs


def check_reach_caps(inside, root, parents, fixed, raw, p, caps):
    """Check every proposed marginal cap by reconstructing balls, without sorting slopes."""
    def mirror(v):
        o, x, y = v
        return o, root[0]-o-y-x, y

    reflection = {mirror(v) for v in inside} == inside
    assert len(caps) == len(fixed) == len(parents)
    for start, (_, lower), num in zip(parents, fixed, caps, strict=True):
        assert type(num) is int and 0 <= num <= 2**96 and start in inside
        cap = F(num, 2**96)
        assert cap >= lower
        if cap >= (p if root == start else p**2):
            continue
        implied = {}
        boundary = {start, mirror(start)} if reflection else {start}
        for distance in range(11):
            for v in boundary:
                implied[v] = cap*p**distance
            boundary = (set().union(*(base.neighbours("H", v) for v in boundary)) & inside)-implied.keys()
        # If R(start) were strictly bigger, its own term would be
        # strictly bigger, and all other terms at least as large.
        assert sum(weight*max(m, implied.get(v, 0))
                   for (weight, m), v in zip(fixed, parents, strict=True)) >= raw


def verify_turns(inside):
    """Find all six-cycles and count which orders leave the bypass undecided."""
    adj = {u: base.neighbours("H", u) & inside for u in inside}
    orders = [{v: m*v[1]+n*v[2] for v in inside}
              for m, n in product((-2, -1, 1, 2), repeat=2)
              if m != n and abs(m-n) <= 2]
    for sign in (-1, 1):
        ranks = {v: (len(adj[v]) != 2, j) for j, v in enumerate(sorted(inside, reverse=sign < 0))}
        orders.extend((ranks, ranks))
    assert len(orders) == 10
    capacity, debits = {}, defaultdict(int)
    exceptions = 0
    for v, near in adj.items():
        assert 1 <= len(near) <= 3
        turns = {(a, b): set() for a in near for b in near if a < b}
        paths = [(v,)]
        for _ in range(5):
            paths = [(*path, w) for path in paths for w in adj[path[-1]] if w not in path]
        for _, a, l, m, r, b in paths:
            if b in near and a < b:
                turns[a, b].update(j for j, order in enumerate(orders)
                                   if (j < 6 or len(near) == 2)
                                   and order[v] < min(order[l], order[m], order[r]))
        covered = set()
        unprotected = 0
        for (a, b), indices in turns.items():
            if indices:
                assert len(indices) >= 2 and not covered & indices
                covered.update(indices)
                if len(near) == 2:
                    capacity[v] = len(indices)//2-1
            else:
                assert len(near) == 3
                if min(len(adj[a]), len(adj[b])) < 2:
                    continue
                unprotected += 1
                choices = [t for t in (a, b) if len(adj[t]) == 2]
                if choices:
                    debits[min(choices)] += 1
                else:
                    exceptions += 1
        assert unprotected <= 1
    assert exceptions <= 2 and all(capacity[v] >= debit for v, debit in debits.items())


def verify_entropy(proof, p, s, e):
    assert proof["rule"] == "hexagon-entropy-v1" and F(149, 250) <= s < p <= F(3, 5)
    extra = F(proof["increment"])
    assert 0 <= 453*extra <= 47*(e-1) and e+extra <= 2
    a, rate = F(67, 250), F(3, 5)
    assert a <= s**3/(1-s**3)
    # Compare exp(2500 J) with exp(-2500 * .53 * rate log(rate)).
    j = ((1+a)**int(2500*rate*(1+a)) * a**int(2500*(1-rate)*a)
         / (a+rate)**int(2500*(a+rate)))
    assert j*rate**int(25*53*rate) <= 1
    return extra


def h_rows(r, tube, move, *, direct=False):
    """For a direct sweep return charges only; no upper bound comes from the skeleton."""
    p, q, s = map(F, (r["p"], r["q"], move["exit_occupation"]))
    if direct:
        assert 0 < s == p < 1 and all(item["num"] == 0 for item in tube["selectors"])
        assert set(move) == {"exit_occupation", "bridges", "selector_witness", "reach_rule"}
    else:
        e = F(move["exponent"])
        assert 0 < s < p < 1 and 1 <= e <= 2 and base.dyadic_floor(p, e) >= s
        assert move["grid"] == 2**96 and len(move["chords"]) == 4
    assert r["scale"] == tube["scale"] == base.S
    assert r["rate_scale"] == 1 and F(tube["p"]) == p
    assert tube["complete"] and tube["frontier_pruning"] == "none"
    w = move["selector_witness"]
    x, tilt = w["multiplier"], F(w["tilt"])
    assert tilt == q*F(w["ratio"]) > 1 and w["grid"] == 10**10
    # Start from strictly positive charges before any dual correction.
    # This lets us undo the old profile amounts without reversing a clip.
    zeros = dict(tube, p=str(s), selectors=[dict(item, num=0) for item in tube["selectors"]])
    info = dict(kind="reweighted", proof=dict(
        bridges=move["bridges"], remainder_rule="max-over-selectors-v1",
        overlap_rule="contact-branch-caps-v1", ratio="1", tilt=str(tilt),
        parent_dual=[[] for _ in range(4)], multiplier=x, one_step_verified=False,
        saved_lower=["0"]*4, row_upper=["0"]*4, remainder=["0"]*4))
    charges = []
    base.row_proof("H", dict(r, p=str(s), q=str(tilt), verified=False), info,
                   [F()]*4, charge_plan=(zeros, charges))
    types = [tuple(v["entrance"]) for v in r["rows"]]
    rule = move.get("reach_rule")
    assert rule in (None, "reflected-two-neighbours-v1")
    raw = list(map(F, r["factors"]))
    weights = [a*b for a, b in zip(raw, x, strict=True)]
    assert len(w["parent_dual"]) == len(move["bridges"]) == 4
    individual = w.get("envelope_rule")
    assert individual in (None, "per-contact-v1")
    words = w.get("payment_rule")
    assert words in (None, "five-bit-prices-v1")
    faces = w.get("interior_rule")
    assert faces in (None, "inner-hexagons-v1")
    multiplicities(bool(words))
    caps = move.get("reach_caps")
    assert caps is None or len(caps) == 4
    extra = verify_entropy(move["entropy"], p, s, e) if not direct and "entropy" in move else F()
    seen, rows, paid = {}, [], set()
    for i, row in enumerate(r["rows"]):
        assert min(charges[i]) > 0
        items = [item for item in tube["selectors"] if item["entrance"] == row["entrance"]]
        pos = {tuple(item["site"]): j for j, item in enumerate(items)}
        parent = {z: tuple(items[k]["parent"]) for z, k in pos.items()}
        assert len(pos) == len(items) and all(t["closed"] is None for t in items)
        plan = move["bridges"][i]
        inside, _ = base.support("H", r, row, full=True)
        if extra:
            verify_turns(inside)
        credits = {(tuple(z), tuple(y)): F(c) for z, y, c in plan["joint"]}
        root = tuple(row["root_vertex"])
        sites = base.five_sites(plan, inside, root, credits)
        arcs = paths(plan, parent, root)
        internal = {(tuple(out[0]), tuple(out[-1])): list(map(tuple, path)) for path, out in plan["paths"]}
        for z, (d, left, right, first, further) in sites.items():
            k = pos[z]
            j = types.index(tuple(items[k]["target"]))
            l2, = set(arcs[left])-{z}
            r2, = set(arcs[right])-{z}
            kind = d+2 if faces else d
            if faces:
                path = [parent[l2]]
                for a, b in ((l2, left), (left, z), (z, right), (right, r2)):
                    assert internal[a, b] == internal[b, a][::-1]
                    path.extend(internal[a, b][1:])
                check_inner_geometry(d, path, root, inside)
            key = f"{kind}:{j}"
            vector = [F(1)]
            second = []
            for a, (b, prev) in zip(first, further, strict=True):
                assert prev == a
                t, = base.neighbours("H", a)-{b, z}
                second.append(t)
                child = types.index((a[0], z[2]-a[2]))
                vector.append(s*tilt**(a[2]-z[2])*weights[child]/weights[j])
            assert len({z, *first, *second}) == 5
            assert not (set(second) & (base.neighbours("H", parent[z]) | {parent[z]}))
            if d == 1:
                assert second[1] == parent[right]
            for b, a in further:
                child = types.index((b[0], a[2]-b[2]))
                vector.append(s*s*tilt**(b[2]-z[2])*weights[child]/weights[j])
            actual = [v*x[j] for v in vector]
            name = f"{key}:{i}:{k}" if individual else key
            coeff = w["envelope"][name]
            if key not in seen:
                seen[key] = (actual, price_checks(kind, s, actual, w["tables"][key], bool(words)))
            assert actual == seen[key][0]
            if name not in paid:
                verify_envelope(seen[key][1], coeff)
                paid.add(name)
            price = tilt**z[2]*weights[j]/weights[i]
            old_l, old_r, cost = base.five_costs(d, s)
            charges[i][k] -= price*base.branch_price(cost, d, s, *vector[1:])
            charges[i][pos[left]] += price*old_l
            charges[i][pos[right]] += price*old_r
            for a, value in zip((l2, left, z, right, r2), coeff, strict=True):
                charges[i][pos[a]] += price*value/x[j]
        # Reapply the nonnegative reach relations, then clip once.
        for term in w["parent_dual"][i]:
            if term[0] == "neighbours":
                assert rule and all(type(v) is int for v in term[1:])
                _, k, a, b, da, db, val = term
                assert val > 0 and 0 <= min(k, a, b) and max(k, a, b) < len(items)
                centre = tuple(items[k]["parent"])
                near = base.neighbours("H", centre) & inside
                assert len(near) == 2 and centre != root and 1 <= da <= 3 and 1 <= db <= 3
                # Find the two routes afresh in the actual induced graph.
                def possible(v, distance, start=near, vertices=inside, entries=items):
                    dst = tuple(entries[v]["parent"])
                    starts = {dst}
                    for _ in range(distance-1):
                        starts |= set().union(*(base.neighbours("H", t) for t in starts)) & vertices
                    return starts & start
                left, right = possible(a, da), possible(b, db)
                assert left and right and left | right == near
                amount = F(val, x[i])*s
                charges[i][k] -= amount*(s+1/s)
                charges[i][a] += amount/s**(da-1)
                charges[i][b] += amount/s**(db-1)
                continue
            kind, a, b, length, val = term
            assert kind == "reach" and all(type(v) is int for v in (a, b, length, val))
            assert 0 <= a < len(items) and 0 <= b < len(items) and 0 <= length <= len(inside) and val > 0
            reached = {tuple(items[a]["parent"])}
            for _ in range(length):
                reached |= set().union(*(base.neighbours("H", u) for u in reached)) & inside
            assert tuple(items[b]["parent"]) in reached
            charges[i][a] -= F(val, x[i])*s**length
            charges[i][b] += F(val, x[i])
        if direct:
            rows.append([max(F(), v) for v in charges[i]])
            continue
        rem = F(row["weight_upper_num"], base.S)
        fixed = []

        def mirror(v, orbit=root[0]):
            return (v[0], -(v[1]+v[2])+(orbit-v[0]), v[2])

        symmetric = rule and set(map(mirror, inside)) == inside
        for item in items:
            assert 0 <= item["num"] <= base.S
            j = types.index(tuple(item["target"]))
            factor = q**item["site"][2]*raw[j]/raw[i]
            m = F(item["num"], base.S)
            if symmetric:
                reflected = items[pos[mirror(item["site"])]]
                assert tuple(reflected["parent"]) == mirror(item["parent"])
                m = max(m, F(reflected["num"], base.S))
            fixed.append((factor, m))
            rem -= factor*m
        total, peak = F(), F()
        if caps is not None:
            check_reach_caps(inside, root, [tuple(t["parent"]) for t in items], fixed,
                             F(row["weight_upper_num"], base.S), p, caps[i])
        for j, ((factor, m), line, value) in enumerate(zip(fixed, move["chords"][i], charges[i], strict=True)):
            room = rem if caps is None else min(rem, factor*(F(caps[i][j], 2**96)-m))
            if extra and min(p, m+room/factor) <= p**6:
                assert room >= 0 and all(type(k) is int and k >= 0 for k in line)
                a, b = (F(k, 2**96) for k in line)
                for z in (m, m+room/factor):
                    if z:
                        assert ((a+b*(z-m))*base.dyadic_floor(1/z, e+extra)
                                * base.dyadic_floor(p**6, extra) >= 1)
            else:
                a, b = base.check_chord(line, m, room, factor, p, s, False, e)
            total += a*max(F(), value)
            peak = max(peak, b*value/factor)
        rows.append(total+rem*peak)
    assert set(seen) == set(w["tables"]) and paid == set(w["envelope"])
    if direct:
        assert len(rows) == 4
        return rows
    assert rows == list(map(F, w["row_upper"])) and max(rows) < 1
    return tilt


def moment(x, y, z, n, u, v, w):
    """Check that v dominates the Hölder majorant built from u and w.

    For extrapolation v is a measured lower bound, so this verifies
    that the proposed u is small enough. For interpolation v is a cap.
    """
    assert 0 < x <= y <= z < 1 and x < z and 0 <= min(u, v, w)
    t = (y-x)/(z-x)
    d, b = t.denominator, t.numerator
    assert d <= 64 and 0 < n <= 400
    factor = max(j**d/(i**(d-b)*k**b) for i, j, k in ((x, y, z), (1-x, 1-y, 1-z)))
    return v**d >= u**(d-b)*w**b*factor**n


@lru_cache(maxsize=256)
def second_layer_counts(links, degree):
    """Fix the second layer and count first layers having an available neighbour."""
    result = [0]*(len(links)+degree+2)
    for mask in range(1, 1 << len(links)):
        usable = 0
        for j, edge in enumerate(links):
            if mask >> j & 1:
                usable |= edge
        for i in range(1, degree+1):
            result[1+mask.bit_count()+i] += comb(degree, i)-comb(degree-usable.bit_count(), i)
    return tuple(result)


def terminal_profile(inside, centre, closed):
    immediate = sorted((base.neighbours("T", centre) & inside)-{closed})
    reached = {centre, *immediate}
    edges = defaultdict(int)
    for j, v in enumerate(immediate):
        for u in (base.neighbours("T", v) & inside)-reached-{closed}:
            edges[u] |= 1 << j
    return reached | set(edges), second_layer_counts(tuple(sorted(edges.values())), len(immediate))


def check_layer_bound(inside, root, entries, p, s, rem, cutoff, observed):
    """Dual tail bound: unspent mass pays the cutoff likelihood ratio."""
    n = len(inside)
    assert 0 < p < s < 1 and 0 <= cutoff <= n and rem >= 0 and type(observed) is int
    sums = defaultdict(F)
    for parent, closed, weight in entries:
        assert root in inside and parent in inside and closed not in (parent, root)
        assert closed is None or closed in inside
        a, x = terminal_profile(inside, root, closed)
        b, y = terminal_profile(inside, parent, closed)
        assert not a & b
        sums[(x, y, n-len(a)-len(b)-int(closed is not None))] += weight

    def tail(u):
        total = F()
        for (x, y, free), weight in sums.items():
            assert free >= 0
            # Count the free vertices first, leaving only the endpoints.
            a, b = u.numerator, u.denominator-u.numerator
            tails = [0]*(free+2)
            for j in range(free, -1, -1):
                tails[j] = tails[j+1]+comb(free, j)*a**j*b**(free-j)
            count = 0
            for i, left in enumerate(x):
                for j, right in enumerate(y):
                    if left and right:
                        k = i+j
                        t = min(free+1, max(0, cutoff+1-k))
                        count += left*right*a**k*b**(n-free-k)*tails[t]
            total += weight*count
        return total/u.denominator**n

    ratio = (s/p)**cutoff*((1-s)/(1-p))**(n-cutoff)
    exact = tail(s)+ratio*max(0, rem-tail(p))
    if cutoff == 0:
        exact = tail(s)
    assert 0 <= exact <= F(observed, base.S) < exact+F(1, base.S)
    return F(observed, base.S)


def t_rows(r, move):
    """Recover the T prices independently and price only the remaining mass at its maximum."""
    assert move["grid"] == 2**96 and r["rate_scale"] == 3 and r["scale"] == base.S
    left, right = [base.read(ref["path"], ref["sha256"]) for ref in move["tube_pair"]]
    p, l, s, h = map(F, (r["p"], left["p"], move["exit_occupation"], right["p"]))
    assert 0 < p < l <= s <= h < F(1, 2) and F(1, 4) <= l < h
    assert left["width"] == right["width"]
    for key in ("scale", "method", "family", "mask", "exit_rule", "frontier_pruning", "complete"):
        assert left[key] == right[key]
    for a, b in zip(left["selectors"], right["selectors"], strict=True):
        assert dict(a, num=b["num"], peak=b["peak"]) == b
    w, q = move["selector_witness"], F(r["q"])
    zero = dict(left, p=str(s), selectors=[dict(item, num=0) for item in left["selectors"]])
    proof = dict(w, bridges=move["bridges"], remainder_rule="max-over-selectors-v1",
                 overlap_rule="contact-branch-caps-v1", one_step_verified=False,
                 row_upper=["0"]*4, saved_lower=["0"]*4, remainder=["0"]*4)
    charges = []
    tilt = base.row_proof("T", dict(r, p=str(s), verified=False), dict(kind="reweighted", proof=proof),
                          [F()]*4, charge_plan=(zero, charges))
    types = [row["entrance"] for row in r["rows"]]
    weights = list(map(F, r["factors"]))
    assert len(move["interpolation"]) == len(w["row_upper"]) == 4
    rule = move.get("remainder_rule")
    assert rule in (None, "endpoint-balls-v1")
    for i, row in enumerate(r["rows"]):
        inside, _ = base.support("T", r, row, full=True)
        root = tuple(row["root_vertex"])
        line = move["interpolation"][i]
        selected = [j for j, a in enumerate(left["selectors"]) if a["entrance"] == row["entrance"]]
        rem, total, peak, caps = F(row["weight_upper_num"], base.S), F(), F(), {}
        entries = []
        for j, price, pair in zip(selected, charges[i], line["bounds"], strict=True):
            a = left["selectors"][j]
            c = tuple(a["closed"]) if a["closed"] is not None else None
            n = base.tube_count("T", inside, root, tuple(a["parent"]), c, left["width"])

            def hi(doc, j=j, n=n):
                entry, cap = doc["selectors"][j], doc["max_states"]
                assert type(cap) is int and 1 <= entry["peak"] <= cap <= 500000
                assert type(entry["num"]) is int and 2**50 <= entry["num"] <= base.S
                return min(F(1), F(entry["num"]+1, 2**84*(2**44-n*(cap+1))))

            assert all(type(v) is int for v in pair)
            lower, upper = (F(v, 2**96) for v in pair)
            assert moment(p, l, h, n, lower, F(a["num"], base.S), hi(right))
            assert moment(l, s, h, n, hi(left), upper, hi(right))
            site = tuple(a["site"])
            factor = q**site[2]*weights[types.index(a["target"])]/weights[i]
            entries.append((tuple(a["parent"]), c, factor))
            caps[site] = max(caps.get(site, 0), factor)
            rem -= lower*factor*(1-p if c is not None else 1)
            total += price*upper*(1-s if c is not None else 1)
            peak = max(peak, price/factor)
        maximum = sum(caps.values())
        if rule:
            rest = check_layer_bound(inside, root, entries, p, s, rem,
                                     line["cutoff"], line["remainder_upper_num"])
        else:
            rest = base.transported(len(inside)-1, line["cutoff"], p, s, rem,
                                    s*maximum, p*maximum, line["remainder_upper_num"])
        assert total+peak*rest == F(w["row_upper"][i]) < 1
    return tilt


def verify(doc):
    assert doc["verified"] is True
    if doc["method"] == "site-rim-tube-interpolation-v1":
        assert ("reach_caps" in doc["H"]) == ("remainder_rule" in doc["T"])
        verify_bracket(doc, h_rows, t_rows)
    else:
        assert doc["method"] == "site-visible-rim-v1"
        verify_bracket(doc, h_rows)


if __name__ == "__main__":
    verify(json.loads(Path(sys.argv[1]).read_bytes()))
