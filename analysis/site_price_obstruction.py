"""Limits of the four-weight contact test on H14/T9, including branch caps.

This bounds the best endpoint obtainable by a particular sufficient test.
It makes no assertion that the physical crossover coefficient exceeds it.
See Section 6.5 of reports/site_crossover_certificate.md for the proof.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from site_certificate_crosscheck import five_costs, five_price
from site_contact_profiles import _honeycomb_prices
from site_crossover_certificate import reciprocal_log_bound
from site_exit_bridges import chain_discounts, compulsory_laws, simultaneous_open
from site_exit_tubes import selectors
from site_induced_exit import entrance_types, neighbourhood, row_graph
from site_parent_relations import inequality
from site_priced_exit import parameters, require, save, support
from site_strip_certify import SCALE, adjacency


# Threshold, largest tested occupation, mask, power, tilt and comparison vector.
PROBES = {
    "H": (Q(149, 250), Q(5, 8), [14, -11, 24], 8, Q(521, 400), (11600, 7981, 11676, 6769)),
    "T": (Q(101, 250), Q(1, 2), [9, -10, 15], 4, Q(4367, 4000), (13130, 11498, 7928, 6066)),
}

# Nonnegative combinations of inequalities in Section 6.6, in billionths.
# The first key is (d, entrance type); each inner key is the pair of
# truth tables of the two increasing last-neighbour events. Feasibility
# follows from scaling at both ends of each cell, not LP optimality.
GATE_Q = Q(1303, 1000)
MIXTURES = {
    (1, 2): {(0, 12): 365311184, (0, 15): 776588000, (10, 0): 146877320, (15, 0): 596000000},
    (2, 0): {(0, 12): 209188505, (0, 15): 776588000, (15, 0): 776588000},
    (1, 1): {(10, 0): 862936778, (10, 15): 457405986, (15, 0): 596000000},
    (2, 3): {(0, 12): 1210814718, (0, 15): 457405986, (10, 0): 69454369, (15, 0): 457405986},
}


def prepare(tube, f, *, gates=False):
    """Rebuild the geometry once. All paths and eligibility tests are fixed."""
    p, _, mask, power, q, vector = PROBES[f]
    if gates and f == "H":
        q = GATE_Q
    require(tube["family"] == f and Q(tube["p"]) == p and tube["mask"] == mask,
            "wrong obstruction input")
    record = parameters(f, mask, p, q, list(map(Q, vector)))
    cell, types = entrance_types(f, record["exit_rule"])
    kernel, laws, links = support(record, tube, [Q(10**9)]*4)
    index = {key: i for i, key in enumerate(types)}
    result = []
    for i, key in enumerate(types):
        root, _, graph = row_graph(cell, types, key, *mask)
        entries = list(selectors(f, graph))
        groups, law = tuple(kernel[i]), laws[i]
        selected = [v for v in tube["selectors"] if tuple(v["entrance"]) == key]
        masses = [Q(v["num"], SCALE) for v in selected]
        require(min(masses) > 0 and max(masses) <= p**power, "insufficient gain under transport")
        closures = {b for kind, _, b, _ in law.relations if kind == "open"}
        for k, (entry, group, item) in enumerate(zip(entries, groups, selected, strict=True)):
            z, u, closed, target = entry
            require(group[:2] == (index[target], z[2]) and group[4] == k
                    and (k in closures) == (closed is not None)
                    and tuple(item["site"]) == z and tuple(item["parent"]) == u
                    and item["closed"] == (None if closed is None else list(closed)),
                    "misaligned selector")
        extra = {}
        if f == "H":
            witness = links["bridges"][i]
            single, local = {}, {}
            disc, _ = chain_discounts(f, cell, root, graph, entries, witness, p, single,
                                      local_paths=local, joint=True, profiles=True)
            nbr = adjacency(cell)
            arcs = defaultdict(dict)
            for inner, outer in witness["paths"]:
                z, w = tuple(outer[0]), tuple(outer[-1])
                arcs[z][w] = (len(inner)-1, set(map(tuple, outer[1:])))
                require(len(inner)+len(outer) == 6, "long H arc")
            check_reserves(arcs, witness, entries, nbr)
            for k, (z, parent, _, target) in enumerate(entries):
                if any(v[0] == k for v in law.five):
                    continue
                # Both the original and the single-enabled rebates are
                # mixtures of these fixed conditional laws.
                ceiling = local[z][-1] if z in local else single[z]
                require(disc[z] <= single[z] <= ceiling and len(neighbourhood(nbr, z)) == 4,
                        "unsupported H corner")
                step = sum(p*q**(y[2]-z[2])*vector[index[y[0], z[2]-y[2]]]/vector[index[target]]
                           for y in neighbourhood(nbr, z)-{parent, z})
                require(step >= 1 and 1 <= len(arcs[z]) <= 2, "unsupported corner steps")
                extra[k] = ceiling
            require(all(c == Q(1, 16 if d == 3 else 24) and d in (2, 3)
                        and k in extra and all(sign == 1 for _, sign in signed)
                        for k, d, c, signed in law.joint), "different H reserve")
        else:
            require({k for k, *_ in law.joint} == {k for k, *_ in law.fans}
                    and len(law.joint) == len({j for j, *_ in law.joint})
                    and all(d == 3 and c is None and k in closures and groups[k][2] is None
                            for k, d, c, _ in law.joint),
                    "unsupported T joint")
            require(all(cap == 1 and rule is None for _, _, rule, cap, k in groups
                        if k not in law.shared and k not in {j for j, *_ in law.joint}),
                    "unexpected T discount")
        result.append((groups, law, masses, extra))
    return result


def check_reserves(arcs, witness, entries, nbr):
    """The H corner reserves stay at their fixed caps throughout [p,end]."""
    p, end = PROBES["H"][:2]
    parents = {z: u for z, u, _, _ in entries}
    for a, b, credit in witness["joint"]:
        z, w = tuple(a), tuple(b)
        (_, other), = [arc for y, arc in arcs[z].items() if y != w]
        _, sites = arcs[z][w]
        # Conditional conjunctions are nondecreasing even for the two-bit law.
        for law in compulsory_laws(neighbourhood(nbr, z)-{z, parents[z]}):
            gap = simultaneous_open(sites, law, p)-simultaneous_open(sites | other, law, end)
            require(gap >= 2*Q(credit), "variable H reserve")


def shadow(law, masses, lo, hi):
    """Nonnegative lower masses satisfying the dual's marginal relations."""
    m = masses.copy()
    for kind, a, b, k in law.relations:
        if kind == "open":
            m[b] = min(m[b], (1-hi)*masses[b], (1-hi)*masses[a]/hi)
        elif kind == "closed":
            m[b] = min(m[b], (1-hi)*masses[a])
        elif kind == "lower":
            m[k] = min(m[k], masses[b]-hi*masses[a])
    if min(m) < 0:
        return None
    for key in law.relations:
        # The only nonlinear inequality is reach, tightest at hi.
        for s in ((hi,) if key[0] == "reach" else (lo, hi)):
            if sum(m[k]*a for k, a in inequality(key, s)) < 0:
                return None
    return m


@lru_cache(maxsize=512)
def five_lower(d, lo, hi, replay=False):
    """Lower prices from the laws at lo by a uniform likelihood ratio."""
    if replay:
        empty, left, right, both = five_costs(d, lo)[2]
    else:
        _, _, empty, left, right, both = _honeycomb_prices(d, lo)
    change = ((1-hi)/(1-lo))**17 * (lo/hi)**10
    return (empty*(lo/hi)**9, left*change, right*change, both*change)


def steps(edges, q, s, power):
    span = 2*power
    require(all(abs(d) <= span and v > 0 for _, d, v in edges), "invalid successor")
    return tuple(s**power*q**d*v for _, d, v in edges)


@lru_cache(maxsize=8192)
def branch_lower(d, first, further, lo, hi, q=PROBES["H"][4], replay=False):
    # Enclose each nonzero penalty separately in its debit and payback.
    require(all(abs(dh) <= 1 for _, dh, _ in first)
            and all(abs(dh) <= 2 for _, dh, _ in further), "nonlocal H step")
    l, r = steps(first, q, lo, 1)
    a, b = steps(further, q, lo, 2)
    empty, left, right, both = five_lower(d, lo, hi, replay)
    ordinary = lo**2*(1-hi)**2/2, hi**2*(1-lo)**2/2
    contact = (1-hi)*lo**3*(Q(1, 2)-hi**3/6), (1-lo)*hi**3*(Q(1, 2)-lo**3/6)
    return min(five_price((empty, left-x, right-y, both-(x+y)/(2-hi)), hi, l, r)+a*u+b*v
               for u, x in ((0, 0), ordinary) for v, y in ((0, 0), ordinary if d == 2 else contact))


@lru_cache(maxsize=512)
def gate_rows(d, s, replay):
    if replay:
        from site_gate_crosscheck import exterior_rows
        return exterior_rows(d, s)
    from site_gate_bound import inequalities, LAWS
    return dict(zip((None, *LAWS[1:]), inequalities(d, s), strict=True))


@lru_cache(maxsize=4096)
def gate_lower(d, j, first, further, lo, hi, replay=False):
    """A feasible primal lower bound for every dual vector at s in [lo,hi]."""
    r = (Q(1), *steps(first, GATE_Q, lo, 1), *steps(further, GATE_Q, lo, 2))
    rows = gate_rows(d, lo, replay)
    mix = MIXTURES[d, j]
    require(min(mix.values()) > 0, "negative primal coefficient")
    used = [Q()]*5
    cost = Q()
    for pair, n in mix.items():
        a, b = rows[pair]
        # All five resources are probabilities of increasing events in
        # at most four bits (three for the two conditional probabilities).
        for i, v in enumerate(a):
            used[i] += n*v
        cost += n*b
    # At each wiring: the charge numerator uses at most 9+9 bits and
    # nondecreasing debit coefficients. The central marginal uses 9 bits.
    require(min(used) >= 0 and used[0] > 0, "invalid gate resources")
    amount = min(v/w for v, w in zip(r, used, strict=True) if w)*(lo/hi)**4
    return cost*amount*((1-hi)/(1-lo))**18*(lo/hi)**9


def honeycomb(groups, law, m, corners, lo, hi, gates=False, replay=False):
    p = PROBES["H"][0]
    costs = [None]*len(groups)
    for k, l, r, d, side in law.five:
        children = groups[k][2][2][::1-2*side]
        credit = hi**3*(d*m[l]+2*m[r])/10
        if m[k]*five_lower(d, lo, hi, replay)[0] < credit:
            return None
        q = GATE_Q if gates else PROBES["H"][4]
        price = branch_lower(d, children, law.branches[k], lo, hi, q, replay)
        if gates:
            price = min(price, gate_lower(d, groups[k][0], children, law.branches[k], lo, hi, replay))
        costs[k] = m[k]*price-credit
    debits, reserved = defaultdict(Q), defaultdict(Q)
    for k, d, c, signed in law.joint:
        debits[k] += c*hi**d/(1+hi**(d-1))*sum(m[j]*v for j, v in signed)
        reserved[k] += c
    for k, high in corners.items():
        if debits[k] > reserved[k]*m[k]:
            return None
        # At the comparison vector, the two first-neighbour prices sum
        # to at least one. Allow 16 ordinary bits and two two-bit laws.
        costs[k] = m[k]*(1-high-20*(hi-p))-debits[k]
    return costs


def last_two(first, far, lo, hi):
    u, v = first
    a, b = far
    return min(u+v, (1-hi**2)*u+v+lo**2*a, u+(1-hi**2)*v+lo**2*b)


def triangular(groups, law, m, lo, hi):
    q = PROBES["T"][4]
    costs = m.copy()
    # Drop the nonnegative chain overflow charge.
    for k, other in law.shared.items():
        _, _, (f, outer, children), _, _ = groups[k]
        require(f == "T" and len(outer) == 2, "missing T continuation")
        first, far = steps(children, q, lo, 1), steps(outer, q, lo, 2)
        u = last_two(first, far, lo, hi)
        costs[k] = (1-hi)*m[k]+m[other]*min(lo*(1-hi**2), lo*(1-hi)*(u+lo*first[1]))
    fans = {k: (v, x) for k, v, x in law.fans}
    for k, _, _, signed in law.joint:
        v, x = fans[k]
        u = signed[2][0]
        require(signed == ((k, 1), (x, 1), (u, -1), (law.shared[u], 1))
                and k not in law.shared, "wrong T marginals")
        total = sum(m[j]*c for j, c in signed)
        base = m[v]+m[x]-hi*m[u]
        if base < 0:
            return None
        joint = max(0, hi**3/(1+hi**2)*total, total-(1-hi)*base)
        if joint > m[k]:
            return None
        children, outer = zip(*law.branches[k], strict=True)
        cap = last_two(steps(children, q, lo, 1), steps(outer, q, lo, 2), lo, hi)
        costs[k] = m[k]-joint+(1-hi)*min(1, cap)*joint
    return costs


def ratios(f, data, lo, hi, *, gates=False, replay=False):
    p, limit, _, power, _, _ = PROBES[f]
    require(p <= lo <= hi <= limit, "occupation outside test")
    rows, slopes = [], []
    for groups, law, masses, extra in data:
        m = shadow(law, masses, lo, hi)
        if m is None:
            return None
        costs = (honeycomb(groups, law, m, extra, lo, hi, gates, replay) if f == "H"
                 else triangular(groups, law, m, lo, hi))
        if costs is None or min(costs) < 0:
            return None
        terms = [b*v*(lo/p)**power for b, v in zip(law.base, costs, strict=True)]
        rows.append(sum(terms))
        loss = 2 if f == "H" else 4
        slopes.append(sum((key[1]-loss)*v for key, v in zip(groups, terms, strict=True)))
    return rows, slopes


def prove(path, f, *, gates=False, saved=None):
    raw = path.read_bytes()
    data = prepare(json.loads(raw), f, gates=gates)
    p, end, mask, power, q, vector = PROBES[f]
    if gates and f == "H":
        q = GATE_Q
    work, cells = [(p, end, 0)], []
    if saved is not None:
        work = [(Q(x["lo"]), Q(x["hi"]), 16) for x in reversed(saved["intervals"])]
        require(work, "empty interval list")
    while work:
        lo, hi, depth = work.pop()
        result = ratios(f, data, lo, hi, gates=gates, replay=saved is not None)
        if result and min(result[0]) > 1 and min(result[1]) >= 0:
            cells.append(dict(lo=str(lo), hi=str(hi), min_ratio=str(min(result[0])),
                              min_log_slope=str(min(result[1]))))
            continue
        if depth == 16:
            diagnostics = None if result is None else [float(min(row)) for row in result]
            raise ValueError(f"no obstruction on {f} [{lo}, {hi}]: {diagnostics}")
        mid = (lo+hi)/2
        work.extend([(mid, hi, depth+1), (lo, mid, depth+1)])
    require(Q(cells[0]["lo"]) == p and Q(cells[-1]["hi"]) == end
            and all(x["hi"] == y["lo"] for x, y in zip(cells[:-1], cells[1:], strict=True)),
            "occupation gap")
    return dict(family=f, mask=mask, tube=path.as_posix(), sha256=sha256(raw).hexdigest(),
                q=str(q), lower_power=power, vector=list(vector), intervals=cells,
                scale=1 if f == "H" else 3)


def obstruction(h, t, *, gates=False, saved=None):
    probes = [prove(path, f, gates=gates, saved=saved["probes"][i] if saved else None)
              for i, (path, f) in enumerate(((h, "H"), (t, "T")))]
    require(sum(Q(a["intervals"][0]["lo"]) for a in probes) == 1, "occupation gap")
    factor = max(Q(a["q"])**a["scale"] for a in probes)
    doc = dict(method="site-branch-price-obstruction-v2", mode="site", verified=True,
               scope="direct one-step contact-branch-caps-v1 tests on the two specified masks",
               hypotheses="H <= 5/8, T <= 1/2, occupation sum >= 1",
               endpoint_must_exceed=reciprocal_log_bound(factor, lower=True), probes=probes)
    if gates:
        doc.update(method="site-gate-price-obstruction-v1",
                   scope=doc["scope"]+" including all two-bit prices of Section 6.6 on H",
                   mixtures=[[d, j, [[a, b, n] for (a, b), n in mix.items()]]
                             for (d, j), mix in MIXTURES.items()])
    require(saved is None or doc == saved, "different obstruction witness")
    return doc


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("honeycomb", type=Path)
    ap.add_argument("triangular", type=Path)
    ap.add_argument("--gates", action="store_true")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--out", type=Path)
    g.add_argument("--check", type=Path, help="replay the saved cells using explicit exterior enumeration")
    args = ap.parse_args()
    saved = json.loads(args.check.read_bytes()) if args.check else None
    result = obstruction(args.honeycomb, args.triangular, gates=args.gates, saved=saved)
    if args.out:
        save(args.out, result)
    for probe in result["probes"]:
        cells = probe["intervals"]
        print(probe["family"], len(cells), "intervals, minimum ratio and slope",
              *(float(min(Q(d[k]) for d in cells)) for k in ("min_ratio", "min_log_slope")))
    print("Direct upper endpoint must exceed", result["endpoint_must_exceed"])


if __name__ == "__main__":
    main()
