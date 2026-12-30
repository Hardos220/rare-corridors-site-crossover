"""Standard-library replay of the outer hexagon and both weighted exit sums."""
import json
import sys
from fractions import Fraction as F
from functools import cache, lru_cache
from itertools import pairwise, product
from pathlib import Path

import site_certificate_crosscheck as base
import site_rim_crosscheck as rim
import site_rim_paircheck as down
from site_gate_crosscheck import verify_bracket


def near(v):
    return base.neighbours("H", v)


def endpoint_charge(bits):
    """Allocate 90 units to each end; divide 60 + 30 for a tight triple."""
    assert len(bits) == 5 and bits[2]
    total = 0
    for far, left, _, right, last in (bits, bits[::-1]):
        if not far and not left:
            total += 60 if right and last else 90
        elif not far and left and right:
            total += 30
    return total


@lru_cache(maxsize=1)
def endpoint_monotonicity():
    for flags in product((0, 1), repeat=4):
        hits = (*flags[:2], 1, *flags[2:])
        for l, r in product(range(3), repeat=2):
            visible = tuple(b and 2-l <= i <= 2+r for i, b in enumerate(hits))
            assert 0 <= endpoint_charge(visible) <= 180//sum(visible)
            assert endpoint_charge(visible) >= endpoint_charge(hits)


def edge_charge(table, side, hits):
    ll, l, here, other, rr = hits
    assert here
    if not other:
        return endpoint_charge(hits)
    return table[side][ll+2*l+4*rr]


def verify_pair_fees(rows):
    """Compare totals on all six-site words. Shorten both visible arms independently."""
    assert len(rows) == 16
    for pair in rows:
        assert len(pair) == 2 and all(len(v) == 8 for v in pair)
        assert all(type(k) is int and 0 <= k <= 180 for side in pair for k in side)
        for hits in product((0, 1), repeat=6):
            if not (hits[2] and hits[3]):
                continue
            views = hits[:5], hits[:0:-1]
            total = 0
            for side, view in enumerate(views):
                price = edge_charge(pair, side, view)
                total += price
                for left, right in product(range(3), (1, 2)):
                    short = tuple(x if 2-left <= j <= 2+right else 0 for j, x in enumerate(view))
                    assert edge_charge(pair, side, short) >= price
            assert total >= sum(map(endpoint_charge, views))
    return tuple(tuple(tuple(side) for side in p) for p in rows)


def check_routes(arcs, parents, faces, inside):
    """Follow each path or cycle in order; count disjoint unprofiled edges."""
    endpoint_monotonicity()
    pending = set(parents)
    while pending:
        start = min(pending, key=lambda z: (len(arcs[z]), z not in faces, z))
        sequence, visited = [], set()
        previous, z = None, start
        while z in pending:
            sequence.append(z)
            visited.add(z)
            pending.remove(z)
            assert len(arcs[z]) <= 2
            if previous is not None:
                assert previous in arcs[z]
            following = set(arcs[z])-{previous}
            if not following:
                assert len(arcs[start]) <= 1
                break
            w = min(following)
            route = [z, *arcs[z][w]]
            assert len(route) >= 2 and z != w and route[-1] == w
            assert [w, *arcs[w][z]] == route[::-1]
            visited.update(route)
            previous, z = z, w
        else:
            assert z == start and len(arcs[start]) == 2
            count = run = 0
            for v in sequence:
                run = 0 if v in faces else run+1
                count += int(run > 0 and run % 2 == 0)
            assert count >= 5
        assert visited.isdisjoint(inside)
        for v in sequence:
            assert near(parents[v]) & visited == {v}


@lru_cache(maxsize=1)
def laws():
    """Contract the open patch into blocks, including a separate target bit."""
    # Each index denotes one half-edge into the complement. The two
    # occurrences at t and v may lead to different components.
    ports = [1, 2, 4, 8, 16, 4, 1]
    graphs = set()
    for groups in rim.partitions(list(range(8))):
        blocks = []
        for g in groups:
            tags = {u for j, u in enumerate(ports) if g & (1 << j)}
            blocks.append(sum(tags)+(32 if g & 128 else 0))
        graphs.add(tuple(sorted(set(blocks))))
    result = set()
    for graph in graphs:
        outcome = []
        for bits in range(32):
            components = []
            for block in (*graph, 16+2, 16+8):
                hit = block & (bits+32)
                if not hit:
                    continue
                merged = hit
                for part in components:
                    if hit & part:
                        merged |= part
                components = [part for part in components if not part & hit]+[merged]
            live, = [part for part in components if part & 32]
            outcome.append(bool(live & 3)+2*bool(live & 12))
        if any(outcome):
            result.add(tuple(outcome))
    assert len(result) == 146
    return sorted(result)


@lru_cache(maxsize=6)
def patterns(d, s, ends=False, pair=0, rows=()):
    """Enumerate the eight consecutive rim sites and three off-rim sites."""
    assert d in (1, 2) and 0 < s < 1
    assert not pair or (ends and d == 1 and pair in (1, 2) and len(rows) == 16)
    a, b = s.numerator, s.denominator-s.numerator
    configs = []
    for word in range(2048):
        left, right = word & 15, word >> 4 & 15
        l, r = left >> 3, right & 1
        if not (l or r):
            continue
        # Left arm listed from far to near, right arm from near to far.
        pos = [2, 8, 9, 5, 10] if d == 1 else [2, 8, 5, 9, 10]
        bits = sum((word >> j & 1) << i for i, j in enumerate(pos))
        mass = a**word.bit_count()*b**(11-word.bit_count())
        seen = (left == 15, left >> d == 2**(4-d)-1, True, right % 2**d == 2**d-1, right == 15)
        if pair:
            order = (3, 8, 10, 5)
            code = sum(((word >> j) & 1) << k for k, j in enumerate(order if pair == 1 else order[::-1]))
        fees = []
        for mask in range(32):
            if mask & 4:
                hits = tuple(int(hit) & (mask >> i) for i, hit in enumerate(seen))
                fee = endpoint_charge(hits) if ends else rim.charge_unit(hits, True)
                if pair:
                    fee = edge_charge(rows[code], pair-1, hits)
                fees.append(mass*fee)
        configs.append((mass, bits, l+2*r, fees))
    results = []
    for f in laws():
        rhs = [0]*32
        res = [0]*9
        for w, mask, opened, charge in configs:
            outcome = f[mask] & opened
            if outcome == 0:
                continue
            res[0] += w
            for j in (0, 1):
                if not outcome & (1 << j):
                    continue
                res[1+j] += w
                if not (mask >> (2*j) & 1):
                    res[3+j] += w
                    if not mask & 16:
                        res[7+j] += w
                if not (mask >> (2*j+1) & 1):
                    res[5+j] += w
            allowed = f[mask & 27] & opened
            for j, value in enumerate(charge):
                rhs[j] += value
                if allowed:
                    rhs[j+16] += value
        values = [180*v/(1-s)**(int(i >= 3)+int(i >= 7)) for i, v in enumerate(res)]
        assert all(v.denominator == 1 for v in values)
        results.append((tuple(map(int, values)), tuple(rhs)))
    return results


def extra_path(d, path, root, inside):
    """Check the five new sites directly from the ordered nine-site path."""
    if d == 1:
        u, = (near(path[5]) & inside)-set(path)
        t, = (near(path[2]) & inside)-set(path)
        old = set(path) | {u, t}
        exits = (u, path[6], path[8])
    else:
        assert d == 2
        arms = []
        for i in (1, 3, 5, 7):
            arm, = (near(path[i]) & inside)-set(path)
            arms.append(arm)
        exits = []
        for a, b in pairwise(arms):
            v, = near(a) & near(b) & inside
            exits.append(v)
        old = set(path).union(arms, exits)
    outer = []
    for v in exits:
        node, = (near(v) & inside)-old
        outer.append(node)
    a, b, c = outer
    m, = near(a) & near(b) & inside
    n, = near(b) & near(c) & inside
    route = [a, m, b, n, c]
    new = set(route)
    assert len(new) == 5 and not new & old and root not in new
    for i, v in enumerate(route):
        assert near(v) & old == (set() if i % 2 else {exits[i//2]})
        assert near(v) & new == {u for j, u in enumerate(route) if abs(i-j) == 1}
        assert len(near(v) & (inside-old-new)) <= int(i != 2)


@lru_cache(maxsize=2)
def mixtures(d, s):
    """Eliminate open runs from the third and second paths, in that order."""
    links, fixed = rim.inner_path(d)
    n = len(links)
    ports = [*fixed, *(9+i for i, j in enumerate(links) if i in (0, n-1) or j is None)]
    new = [10, 6, 8] if d == 1 else [10, 12, 14]
    order = [*new, *(j for j in ports if j not in new)]
    assert sorted(order) == sorted(ports)
    a, b = s.numerator, s.denominator-s.numerator
    powers = [a**j*b**(n-j) for j in range(n+1)]
    positions = {v: i for i, v in enumerate(rim.profiles(d+2, s))}
    core = rim.core_profiles(d, s)

    @cache
    def index(seed, groups):
        def relabel(x):
            return sum(1 << v for j, v in enumerate(order) if x >> j & 1)
        original = [(1 << 16) | relabel(seed), *map(relabel, groups)]
        weights = {}
        for bits in range(1 << n):
            keep = 511 | (1 << 16) | bits << 9
            key = rim.reduce_ports((v & keep for v in original), bits << 9, links)
            if key[0]:
                weights[key] = weights.get(key, 0)+powers[bits.bit_count()]
        state = [0]*37
        for key, weight in weights.items():
            for j, v in enumerate(core[key]):
                state[j] += weight*v
        return positions[tuple(state)]

    free = [*range(3, len(order)), 9, 10, 12, 13]
    ext = (0, None, 1, None, 2)
    powers5 = [a**j*b**(5-j) for j in range(6)]
    rows = set()
    for blocks in rim.partitions([16, *free]):
        if (1 << 16) in blocks:
            continue
        total = {}
        for bits in range(32):
            keep = 511 | (1 << 16) | bits << 9
            seed, groups = rim.reduce_ports((v & keep for v in blocks), bits << 9, ext)
            if seed:
                j = index(seed, groups)
                total[j] = total.get(j, 0)+powers5[bits.bit_count()]
        assert total
        rows.add(tuple(sorted(total.items())))
    return tuple(sorted(rows))


def average(d, s, rows):
    from math import lcm
    den = lcm(*(v.denominator for _, v in rows))
    rhs = [int(den*v) for _, v in rows]
    return [(tuple(den*sum(rows[i][0][j]*w for i, w in terms) for j in range(5)),
             sum(rhs[i]*w for i, w in terms)) for terms in mixtures(d, s)]


def payments(d, s, table, vector, ends=False, pair=0, fees_by_edge=(), inner_five=False):
    rows = []
    for profile, price in zip(rim.profiles(d+2, s), table, strict=True):
        assert len(price) == 9 and all(type(v) is int and v >= 0 for v in price)
        active = [(j, w) for j, w in enumerate(profile[5:]) if w]
        for res, fees in patterns(d, s, ends, pair, fees_by_edge):
            cost = sum(fees[j]*w for j, w in active)
            assert cost*10**10 <= profile[2]*sum(x*y for x, y in zip(price, res, strict=True))
        rows.append((profile[:5], profile[2]*sum(x*y for x, y in zip(price, vector, strict=True))))
    return average(d, s, rows) if inner_five else rows


def successors(z, u, d, arms, blocked):
    first = [arm[0] for arm in arms]
    assert set(first) == near(z)-{u} and len({z, *arms[0], *arms[1]}) == 9
    assert blocked[0] == arms[0][1] and (d == 1 or blocked[1] == arms[1][1])
    free = []
    for site, exclude in zip(first, blocked, strict=True):
        assert exclude in near(site)
        other, = near(site)-{z, exclude}
        free.append(other)
    c, = near(free[0]) & near(free[1])
    patch = {c, *blocked, *free}
    assert len(patch) == 5 and not patch & {u, *near(u), z, *first}
    assert patch & set(arms[0]+arms[1]) == {arms[0][1], arms[1][1]}
    assert d != 1 or free[1] == arms[1][1]
    assert near(c) & patch == set(free)
    far = []
    for v, a, y in zip(blocked, free, first, strict=True):
        assert not near(v) & patch and near(a) & patch == {c}
        assert len(near(v)-set(first)) == 2
        w, = near(a)-{c, y}
        far.append(w)
    steps = [(y, z, 1) for y in first]
    steps.extend((v, y, 2) for pair in (free, blocked) for v, y in zip(pair, first, strict=True))
    steps.extend((v, a, 3) for v, a in zip(far, free, strict=True))
    assert min(v[2]-z[2] for v, _, _ in steps) >= -2
    return steps


def corrections(dual, items, inside, root, s, unit):
    """Marginal corrections for one sum in unweighted probability units."""
    values = [F()]*len(items)
    parents = [tuple(it["parent"]) for it in items]

    def ball(v, k):
        reached = {v}
        for _ in range(k):
            reached |= set().union(*(near(y) for y in reached)) & inside
        return reached

    for kind, *entry in dual:
        assert all(type(v) is int for v in entry) and entry[-1] > 0
        cost = F(entry[-1], unit)
        if kind == "reach":
            a, b, n, _ = entry
            assert min(a, b) >= 0 and 0 <= n <= len(inside) and parents[b] in ball(parents[a], n)
            values[a] -= cost*s**n
            values[b] += cost
        else:
            assert kind == "neighbours"
            k, a, b, x, y, _ = entry
            assert min(k, a, b) >= 0 and 1 <= x <= 3 and 1 <= y <= 3
            inn = near(parents[k]) & inside
            assert parents[k] != root and len(inn) == 2
            l, r = inn & ball(parents[a], x-1), inn & ball(parents[b], y-1)
            assert l and r and l | r == inn
            values[k] -= cost*(1+s*s)
            values[a] += cost*s**(2-x)
            values[b] += cost*s**(2-y)
    return values


def lifted_reaches(record, tube, lift):
    """Check the lower endpoint of each full-mask reach using 160-bit roots."""
    assert lift["rule"] == "honeycomb-reach-power-v1"
    source = base.read(lift["path"], lift["sha256"])
    low, p, e = map(F, (source["p"], record["p"], lift["exponent"]))
    assert 0 < low < p < 1 and 0 < e <= 1 and base.dyadic_floor(1/low, e) >= 1/p
    assert source["method"] == "site-selector-tubes-v1" and source["complete"] is True
    assert source["frontier_pruning"] == "none" and source["scale"] == base.S
    assert source["family"] == tube["family"] == "H" and F(tube["p"]) == p
    assert source["exit_rule"] == record["exit_rule"] == "bk-induced-path-v1"
    assert source["mask"] == tube["mask"] == [record["mask"][k] for k in ("radius", "bottom", "top")]
    assert type(source["width"]) is int and 1 <= source["width"] <= 24
    result = []
    for old, new, n in zip(source["selectors"], tube["selectors"], lift["lower_num"], strict=True):
        assert old["closed"] is None and new["closed"] is None
        assert all(old[k] == new[k] for k in ("entrance", "target", "parent", "site"))
        assert type(n) is int and type(old["num"]) is int and 0 <= old["num"] <= n <= base.S
        if n > old["num"]:
            assert old["num"] and F(n, base.S) <= base.dyadic_floor(F(old["num"], base.S), e)
        result.append(dict(new, num=max(new["num"], n)))
    return dict(tube, selectors=result)


def chord_data(row, items, inside, p, s, q, types, raw, i, move, e, extra):
    root = tuple(row["root_vertex"])

    def mirror(v):
        return (v[0], root[0]-v[0]-v[1]-v[2], v[2])

    lookup = {tuple(it["site"]): it for it in items}
    symmetric = set(map(mirror, inside)) == inside
    fixed, parents = [], []
    for it in items:
        u, z = tuple(it["parent"]), tuple(it["site"])
        parents.append(u)
        num = it["num"]
        if symmetric:
            other = lookup[mirror(z)]
            assert mirror(u) == tuple(other["parent"])
            num = max(num, other["num"])
        j = types.index(tuple(it["target"]))
        fixed.append((q**z[2]*raw[j]/raw[i], F(num, base.S)))
    total = F(row["weight_upper_num"], base.S)
    rem = total-sum(m*w for w, m in fixed)
    caps = move["reach_caps"][i]
    rim.check_reach_caps(inside, root, parents, fixed, total, p, caps)
    assert rem >= 0
    result = []
    for (w, m), cap, pair in zip(fixed, caps, move["chords"][i], strict=True):
        room = min(rem, w*(F(cap, 2**96)-m))
        if extra and min(p, m+room/w) <= p**6:
            assert all(type(v) is int and v >= 0 for v in pair)
            a, b = (F(v, 2**96) for v in pair)
            for u in (m, m+room/w):
                if u:
                    assert (a+b*(u-m))*base.dyadic_floor(1/u, e+extra)*base.dyadic_floor(p**6, extra) >= 1
        else:
            a, b = base.check_chord(pair, m, room, w, p, s, False, e)
        result.append((a, b/w))
    return rem, result


def mask_data(family, high, tubes, move):
    """Verify a weighted Young bound by integer powers, without computing roots."""
    assert move["mask_rule"] == "same-mask-young-v1" and move["grid"] == 2**96
    assert not {"chords", "exponent", "entropy", "tube_pair", "reach_caps"} & move.keys()
    raw, other = (base.read(f["path"], f["sha256"]) for f in move["mask_inputs"])
    low, = raw["results"].values()
    assert raw["method"] == "site-finite-box-v2" and raw["family"] == family
    assert low["mask"] == high["mask"] and low["exit_rule"] == high["exit_rule"]
    assert low["rate_scale"] == high["rate_scale"] == (3 if family == "T" else 1)
    l, s, h = map(F, (low["p"], move["exit_occupation"], high["p"]))
    assert 0 < l < s < h < 1 and (family != "T" or h < F(1, 2))
    mix = (s-l)/(h-l)
    b, d = mix.numerator, mix.denominator
    a = d-b
    assert 1 < d <= 64 and len(move["mask_rows"]) == 4
    types = [v["entrance"] for v in high["rows"]]
    for rec, data in ((low, other), (high, tubes)):
        assert rec["complete"] is True and rec["frontier_pruning"] == "none"
        assert len(rec["factors"]) == 4 and min(map(F, rec["factors"])) > 0 and F(rec["q"]) > 1
        assert rec["scale"] == data["scale"] == base.S
        assert data["method"] == "site-selector-tubes-v1" and data["complete"] is True
        assert data["family"] == family and data["exit_rule"] == rec["exit_rule"]
        assert data["frontier_pruning"] == "none" and F(data["p"]) == F(rec["p"])
        assert data["mask"] == [rec["mask"][k] for k in ("radius", "bottom", "top")]
        assert type(data["width"]) is int and data["width"] > 0
        assert [v["entrance"] for v in rec["rows"]] == types
        assert all(it["entrance"] in types for it in data["selectors"])
        assert rec["verified"] is (max(v["weight_upper_num"] for v in rec["rows"]) < base.S)

    def sweep(rec, data, i):
        row = rec["rows"][i]
        inside, exits = base.support(family, rec, row, full=True)
        assert type(row["weight_upper_num"]) is int and row["weight_upper_num"] > 0
        amount = F(row["weight_upper_num"], base.S)
        weights = list(map(F, rec["factors"]))
        expected = {(z, u): (group[0] if k else None) for z, group in exits.items()
                    for k, u in enumerate(group)}
        result = {}
        for it in data["selectors"]:
            if it["entrance"] != types[i]:
                continue
            z, u = tuple(it["site"]), tuple(it["parent"])
            closed = expected.pop((z, u))
            assert it["closed"] == (None if closed is None else list(closed))
            assert it["target"] == [z[0], u[2]-z[2]]
            assert type(it["num"]) is int and 0 <= it["num"] <= base.S
            mass = F(it["num"], base.S)
            if closed is not None:
                mass *= 1-F(rec["p"])
            unit = F(rec["q"])**z[2]*weights[types.index(it["target"])]/weights[i]
            result[z, u] = unit, mass
            amount -= mass*unit
        assert not expected and amount >= 0
        return inside, result, amount

    rows = []
    for i, record in enumerate(move["mask_rows"]):
        graph, left, x = sweep(low, other, i)
        same, right, y = sweep(high, tubes, i)
        assert graph == same and left.keys() == right.keys() and 0 < len(graph) <= 4096
        assert type(record["gain"]) is int and record["gain"] > 0
        g = F(record["gain"], 2**96)
        for u, v, w in ((l, s, h), (1-l, 1-s, 1-h)):
            assert g**d >= (v**d/(u**a*w**b))**len(graph)
        line = []
        for key, value in zip(right, record["powers"], strict=True):
            assert type(value) is int and value > 0
            f = F(value, 2**96)
            u, m = left[key]
            v, t = right[key]
            assert f**d*u**a >= v**a
            multiplier = g*f/v
            line.append((multiplier*((1-mix)*u*m+mix*v*t), multiplier))
        rows.append(((1-mix)*x+mix*y, line))
    return rows


def mask_t_rows(r, tube, move):
    """Regenerate the signed T prices at the target, then charge the two budgets."""
    parts = mask_data("T", r, tube, move)
    w = move["selector_witness"]
    zero = dict(tube, p=move["exit_occupation"], selectors=[dict(it, num=0) for it in tube["selectors"]])
    proof = dict(w, bridges=move["bridges"], remainder_rule="max-over-selectors-v1",
                 overlap_rule="contact-branch-caps-v1", one_step_verified=False,
                 row_upper=["0"]*4, saved_lower=["0"]*4, remainder=["0"]*4)
    charges = []
    q = base.row_proof("T", dict(r, p=move["exit_occupation"], verified=False),
                       {"kind": "reweighted", "proof": proof}, [F()]*4, charge_plan=(zero, charges))
    for (rem, line), prices, limit in zip(parts, charges, w["row_upper"], strict=True):
        total, maximum = F(), F()
        for (a, b), price in zip(line, prices, strict=True):
            assert price >= 0
            total += a*price
            maximum = max(maximum, b*price)
        assert total+rem*maximum == F(limit) < 1
    return q


def check_entropy(proof, p, s, e):
    if proof["rule"] == "hexagon-entropy-v1":
        return rim.verify_entropy(proof, p, s, e)
    assert proof["rule"] == "hexagon-entropy-wide-v2" and F(591, 1000) <= s < F(149, 250)
    assert s < p <= F(3, 5) and 1 < e < 2
    extra = F(proof["increment"])
    gain = F(47 if 317*s**3 >= 67 else 46, 100)
    c = F(67 if gain == F(47, 100) else 65, 250)
    assert s**3 >= c*(1-s**3) and 0 <= (5-gain)*extra <= gain*(e-1) and e+extra <= 2
    x = F(3, 5)
    # Clear denominators independently of the producer's fixed powers.
    from math import lcm
    terms = [(1+c, x*(1+c)), (c, (1-x)*c), (x, x*(1-gain)), (x+c, -x-c)]
    scale = lcm(*(a.denominator for _, a in terms))
    product_bound = F(1)
    for v, a in terms:
        product_bound *= v**int(a*scale)
    assert product_bound <= 1
    return extra


def h_rows(r, tube, move, previous, *, direct=False):
    """In direct mode return two arrays of prices, without inferring a contraction."""
    p, q, s = F(r["p"]), F(r["q"]), F(move["exit_occupation"])
    w = move["selector_witness"]
    tilt, anchor = F(w["tilt"]), F(w["anchor"])
    assert 1 < anchor == F(previous) < tilt == q*F(w["ratio"]) and r["rate_scale"] == 1
    assert w["exterior_rule"] == "outer-hexagon-two-weights-v1" and w["grid"] == 10**10
    assert w["payment_rule"] in ("five-bit-prices-v1", "open-rim-endpoints-v1", "open-rim-pairs-v1")
    ends = w["payment_rule"] != "five-bit-prices-v1"
    pairs = w["payment_rule"] == "open-rim-pairs-v1"
    assert pairs == ("pair_fees" in w)
    pair_rows = verify_pair_fees(w["pair_fees"]) if pairs else ()
    inner_five = w["interior_rule"] == "inner-five-site-path-v1"
    assert inner_five or w["interior_rule"] == "inner-hexagons-v1"
    assert w["envelope_rule"] == "per-contact-v1"
    assert tube["complete"] and F(tube["p"]) == p and tube["scale"] == r["scale"] == base.S
    if "lift_h" in move:
        tube = lifted_reaches(r, tube, move["lift_h"])
    paired = None
    if direct:
        assert 0 < s == p < 1 and anchor == q
        assert set(move) == {"exit_occupation", "bridges", "selector_witness"}
        assert all(it["num"] == 0 for it in tube["selectors"])
    elif "mask_rule" in move:
        assert move["reach_rule"] == "two-neighbours-v1"
        paired = mask_data("H", r, tube, move)
    else:
        assert move["reach_rule"] == "reflected-two-neighbours-v1"
        assert move["grid"] == 2**96 and len(move["reach_caps"]) == len(move["chords"]) == 4
        e = F(move["exponent"])
        assert 0 < s < p < 1 and 1 < e < 2 and base.dyadic_floor(p, e) >= s
        extra = check_entropy(move["entropy"], p, s, e)
    x = w["multiplier"]
    assert len(x) == len(w["parent_dual"]) == len(move["bridges"]) == 4
    split = "anchor_dual" in w
    assert split == ("anchor_envelope" in w)
    if split:
        assert len(w["anchor_dual"]) == 4 and w["anchor_envelope"].keys() == w["envelope"].keys()
    assert all(type(v) is int and v > 0 for v in x)
    raw = list(map(F, r["factors"]))
    weights = [a*b for a, b in zip(raw, x, strict=True)]
    types = [tuple(v["entrance"]) for v in r["rows"]]
    assert types == [(0, -1), (0, 0), (1, 0), (1, 1)] and min(weights) > 0
    rim.multiplicities(True)
    seen, paid, rows = {}, set(), {tilt: [], anchor: []}
    for i, row in enumerate(r["rows"]):
        inside, exits = base.support("H", r, row, full=True)
        if paired is None and not direct:
            rim.verify_turns(inside)
        root = tuple(row["root_vertex"])
        plan = move["bridges"][i]
        items = [it for it in tube["selectors"] if it["entrance"] == row["entrance"]]
        pos = {tuple(it["site"]): k for k, it in enumerate(items)}
        assert len(pos) == len(items) and pos.keys() == exits.keys()
        parent = {z: tuple(items[k]["parent"]) for z, k in pos.items()}
        paired_edges = {}
        for z, k in pos.items():
            assert exits[z] == [parent[z]] and items[k]["closed"] is None
            assert tuple(items[k]["target"]) == (z[0], parent[z][2]-z[2])
        if not direct:
            rem, fixed = (paired[i] if paired is not None else
                          chord_data(row, items, inside, p, s, q, types, raw, i, move, e, extra))
        prices = {rate: corrections(w["anchor_dual" if split and rate == anchor else "parent_dual"][i],
                                    items, inside, root, s, x[i]) for rate in rows}
        credits = {(tuple(a), tuple(b)): F(v) for a, b, v in plan["joint"]}
        assert len(credits) == len(plan["joint"])
        single, gates = {}, {}
        discounts, _ = base.check_arcs("H", row, inside, exits, plan, s, True, True, single, gates, credits)
        arcs = rim.paths(plan, parent, root)
        faces = base.five_sites(plan, inside, root, credits)
        if ends:
            check_routes(arcs, parent, faces, inside)
        internal = {(tuple(b[0]), tuple(b[-1])): list(map(tuple, a)) for a, b in plan["paths"]}
        for z, k in pos.items():
            j = types.index(tuple(items[k]["target"]))
            coeff = {}
            if z in faces:
                d, l, rgt, first, further = faces[z]
                ll, = set(arcs[l])-{z}
                rr, = set(arcs[rgt])-{z}
                path = [parent[ll]]
                for a, b in ((ll, l), (l, z), (z, rgt), (rgt, rr)):
                    assert internal[a, b] == internal[b, a][::-1]
                    path.extend(internal[a, b][1:])
                rim.check_inner_geometry(d, path, root, inside)
                if inner_five:
                    extra_path(d, path, root, inside)
                arms = [arcs[z][l]+arcs[l][ll], arcs[z][rgt]+arcs[rgt][rr]]
                blocked = [(near(y)-{g, z}).pop() for y, (g, _) in zip(first, further, strict=True)]
                assert d != 1 or blocked[1] == parent[rgt]
                vector = [F(x[j])]
                for v, u, n in successors(z, parent[z], d, arms, blocked):
                    idx = types.index((v[0], u[2]-v[2]))
                    vector.append(s**n*tilt**(v[2]-z[2])*weights[idx]/raw[j])
                key = f"{d+2}:{j}"
                role = 0
                if pairs and d == 1 and rgt in faces:
                    assert faces[rgt][:3] == (1, rr, z) and arcs[z][rgt] == [rgt]
                    assert j in (1, 2)
                    role = j
                    key += ":pair"
                    # Walk around the opposite side of the common hexagon.
                    l0, b0 = arms[0][0], arms[1][1]
                    a0, = near(l0)-{z, arms[0][1]}
                    c0, = near(a0) & near(b0)
                    paired_edges[z] = (rgt, role, (l0, a0, c0, b0))
                if key not in seen:
                    seen[key] = vector, payments(d, s, w["tables"][key], vector, ends, role,
                                                 pair_rows if role else (), inner_five)
                assert vector == seen[key][0]
                name = f"{key}:{i}:{k}"
                line = w["envelope"][name]
                rim.verify_envelope(seen[key][1], line)
                paid.add(name)
                coeff = {a: F(b, x[j]) for a, b in zip((ll, l, z, rgt, rr), line, strict=True)}
                if split:
                    other = w["anchor_envelope"][name]
                    rim.verify_envelope(seen[key][1], other)
                    weak = {a: F(b, x[j]) for a, b in zip((ll, l, z, rgt, rr), other, strict=True)}
            elif z in discounts:
                saving, step = discounts[z], single[z]
                if z in gates:
                    degree, a, b = gates[z]
                    g = 1-(1-s)**degree
                    part = (1-g)/(1+(1-s)*g)
                    saving += part*(a-saving)
                    step += part*(b-step)
                cost, reserve = 1-saving, F()
                for y in arcs[z]:
                    if (z, y) in credits:
                        n = len(internal[z, y])-1
                        reserve += credits[z, y]
                        coeff[y] = -credits[z, y]*s**n/(1+s**(n-1))
                gap = step-saving
                assert 0 <= gap and cost >= reserve
                if gap*(2-s) <= s*(1-step-reserve):
                    total = sum(s*tilt**(y[2]-z[2])*weights[types.index((y[0], z[2]-y[2]))]/weights[j]
                                for y in near(z)-{parent[z]})
                    cost = min(cost, 1-step+gap*(total-1)*(2-s)/s)
                coeff[z] = cost+sum(coeff.values())
            else:
                coeff[z] = F(1)
            for rate, charges in prices.items():
                chosen = weak if split and rate == anchor and z in faces else coeff
                for y, amount in chosen.items():
                    charges[pos[y]] += amount*rate**z[2]*weights[j]/weights[i]
        for z, (other, role, bypass) in paired_edges.items():
            assert paired_edges[other] == (z, 3-role, bypass[::-1])
        for rate, charges in prices.items():
            if direct:
                rows[rate].append([(tilt/rate)**2*max(F(), v) for v in charges])
                continue
            known, peak = F(), F()
            for (a, b), price in zip(fixed, charges, strict=True):
                known += a*max(0, price)
                peak = max(peak, b*price)
            rows[rate].append((tilt/rate)**2*(known+rem*peak))
    assert paid == set(w["envelope"]) and seen.keys() == w["tables"].keys()
    assert pairs == any(key.endswith(":pair") for key in seen)
    if direct:
        return rows[tilt], rows[anchor]
    for rate, key in ((tilt, "row_upper"), (anchor, "anchor_upper")):
        assert rows[rate] == list(map(F, w[key])) and max(rows[rate]) < 1
    return tilt


def verify(doc):
    if not __debug__:
        raise RuntimeError("enable assertions to verify the exterior comparison")
    assert doc["verified"] is True and doc["method"] == "site-outer-hexagon-v1"
    parent = base.read(doc["certificate"], doc["certificate_sha256"])
    keys = parent["a_star"]["upper_sources"]
    h, t = [parent["sources"][keys[f]] for f in ("H", "T")]
    assert h["proof"]["overlap_rule"] == "contact-branch-caps-v1"
    def tri(r, move):
        if "priced_remainder" in move:
            assert "ring_rule" in move["selector_witness"] and "extension_rule" in move
        if "ring_rule" in move["selector_witness"]:
            import site_triangle_check
            proof = t["proof"]
            return site_triangle_check.verify(r, base.read(proof["tubes"], proof["tubes_sha256"]),
                                              move, proof, mask_data)
        if "tube_transfer" in move:
            assert set(move) == {"tube_transfer", "cutoffs", "exit_occupation", "selector_witness"}
            assert F(r["p"]) < F(move["exit_occupation"]) < F(1, 2)
            rows = [F(v["weight_upper_num"], base.S) for v in r["rows"]]
            return base.row_proof("T", r, t, rows, move)
        if "mask_rule" in move:
            proof = t["proof"]
            return mask_t_rows(r, base.read(proof["tubes"], proof["tubes_sha256"]), move)
        if "tube_pair" in move:
            return rim.t_rows(r, move)
        return down.t_rows(r, move, t)
    verify_bracket(doc, lambda r, tube, move: h_rows(r, tube, move, h["proof"]["tilt"]), tri)


if __name__ == "__main__":
    verify(json.loads(Path(sys.argv[1]).read_bytes()))
