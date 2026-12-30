"""Separate arithmetic check of the short-mask obstruction in Section 6.39.

Use the saved v4 routes from the H596 certificate and prices relative to
each centre. No generator, fitting code, or floating-point comparisons.
"""
import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

from site_exit_replay import mask_graph, neighbours

if not __debug__:
    raise RuntimeError("assertions required")

P = Q(101, 250)
MASK = [9, -10, 15]
TYPES = [-2, -1, 1, 2]
PIN = {
    "bk_v2/cover/quotient_window_h15_t11.json": "6bd22a536ea19c613dc64d3e4548cb8103d73c7b549640be955b0fe2aea6708e",
    "8345/out/T404_s9.json": "003002284e8d9e104512bca60d4d0a6585b265eda3a52b605a19db0e9ba406e7",
    "8343/out/T404_l9.json": "aaf77265807b314ce0e42545fd36f263abd8c1bb51b20507e3667f06e97b90fe",
    "8447/out/check_T404_r9.json": "736be69f42e40ce218ca64997e05035ebf55093ef662fb6635c7d8ce54f9ac5d",
}
BRIDGES = "bk_v2/cover/via97_h596w9_t402_t404_h15_t11_59595.json"
BRIDGES_SHA = "dac4dc849125375fcea9e50001e1d3dc5ae0e05bcafa27635f0d718eda2a3ee8"


def log_hi(x):
    assert 1 < x < 3
    z = (x-1)/(x+1)
    return 2*sum(z**k/k for k in range(1, 26, 2))+2*z**27/(27*(1-z*z))


def outside(doc, window):
    factors = window["spectral_per_B"]
    p, r, goal = Q("0.5915"), Q("0.5914"), Q("0.5947")
    lo = Q(factors[str(p)][0])
    hi = Q(factors[str(r)][1])
    x = min(lo**33/hi**32*(u*v**32/w**33)**30
            for u, v, w in ((goal, r, p), (1-goal, 1-r, 1-p)))
    # Round the survival factor down before the independent logarithm test.
    x0 = Q((x*2**64)//1, 2**64)
    assert log_hi(1/x0) < Q(5, 19)
    t = Q(factors["83/200"][0])
    cap = Q("1.0269")
    assert Q("0.415")**10269 < Q("0.4053")**10000 and cap*log_hi(1/t) < Q(5, 19)
    assert doc["exterior"] == {"H_secant_exponent": 32, "H_survival_gt_or_equal": str(x),
                                "T_survival_gt_or_equal": str(t), "T_power_cap": str(cap)}
    assert window["quotient_optimum_lt"] == "3.668853"
    assert Q(doc["width_with_H15_T11_gt"]) == Q(131147, 10**6)


def near(z):
    return neighbours("T", z)


def geometry(plan, entrance, items, raw):
    root, _, graph, selectors = mask_graph("T", MASK, (0, entrance))
    assert len(graph) == 398 and len(selectors) == len(items) == 142
    site, lower, original = {}, {}, {}
    for item in items:
        z, a = tuple(item["site"]), tuple(item["parent"])
        closed, target = selectors.pop((z, a))
        assert a != root and item["closed"] == (list(closed) if closed else None)
        key = z, int(closed is not None)
        assert key not in site and list(target) == item["target"]
        site[key] = a
        lower[key] = Q(item["num"], 2**128)
        original[key] = Q(43, 40)**z[2]*Q(raw["factors"][TYPES.index(target[1])])/Q(
            raw["factors"][TYPES.index(entrance)])
    assert not selectors and max(original.values()) < 32
    routes = {tuple(z): tuple(map(tuple, path)) for z, path in plan["detours"]}
    fans = {tuple(z): tuple(map(tuple, path)) for z, path in plan["alternate"]}
    assert len(routes) == 67 and set(routes) == set(map(tuple, plan["eligible"]))
    assert len(fans) == 62 and set(fans) == set(map(tuple, plan["fans"]))
    assert len(plan["paths"]) == 67 and len({path[0] for path in routes.values()}) == 67
    for (u, x), (z, w) in plan["paths"]:
        u, x, z, w = map(tuple, (u, x, z, w))
        w0, a, b, c = routes[z]
        assert w == w0 and w in near(z) and w[2] > z[2] and u in graph[x]
        assert site[z, 0] == u == site[w, 1] and site[w, 0] == x
        assert near(z)-near(u)-{u} == {a, b, c} and b in near(a) & near(c) and a in near(w)
        if z in fans:
            path = fans[z]
            assert path[0] == site[z, 1] and path[3] == x and len(path) == 4
            assert graph[u] == set(path) and all(path[j+1] in graph[path[j]] for j in range(3))
        if w in routes:
            assert w in fans
    return site, routes, fans, lower, original


def coefficients(geometry_data, height_test, i, l, h, q, v):
    """Accumulate a signed four-term fan list in relative entrance units."""
    site, routes, fans = geometry_data[:3]
    c = {key: Q() for key in site}
    for key, parent in site.items():
        z, index = key
        j = TYPES.index(parent[2]-z[2])
        base = q**z[2]*v[j]/v[i]
        if height_test:
            base *= Q(z[2]+22, 26) if z[2] > 4 else 0
        if not base:
            continue

        def fan(target, value, base=base):
            assert target in fans
            nxt = routes[target][0]
            for entry, sign in (((target, 0), 1), ((target, 1), -1), ((nxt, 0), -1), ((nxt, 1), -1)):
                c[entry] += sign*value*base*h/2

        def choices(a, b, z=z, j=j):
            def resource(x, prev, distance):
                assert x in near(prev) and abs(x[2]-z[2]) <= 2*distance
                return l**distance*q**(x[2]-z[2])*v[TYPES.index(prev[2]-x[2])]/v[j]

            left, right = resource(a, z, 1), resource(b, z, 1)
            costs = [left+right]
            split = []
            for u, other, x, y in ((a, b, left, right), (b, a, right, left)):
                outside = near(u)-{z}-near(z)
                far, = [w for w in outside if len(near(w) & outside) == 1 and w not in near(other)]
                last = resource(far, u, 2)
                costs.append((1-h*h)*x+y+l*l*last)
                split.append((1-h*h)*x+y+l*l*(1-h)*last)
            return left, right, min(costs), min(split)

        if index or z not in routes:
            c[key] += base
            if index and z in fans:
                a, b = near(z)-near(parent)-{parent, routes[z][0]}
                union = choices(a, b)[2]
                fan(z, h+(1-h)*max(0, 1-union))
            continue
        w, _, b, d = routes[z]
        x, y, union, separated = choices(b, d)
        old = (1-h**3*(h+(1-l)*h**2))*min(l*(1-h**2), l*(1-h)*(union+l*y))
        new = l*(1-h)*((1-h**3)*(separated+l*y)+(1-h)*(l**3-h**5)*y)
        fee = min(old, new)
        debit = Q()
        if w in routes:
            debit = (1-h)*(h*h-(1-h)*(l*l-h**5)*min(1, x+y))
            fan(w, debit+h*fee)
        c[key] += base*(1-h-debit)
        c[w, 1] += base*(fee+debit)
    return c


def test_row(c, data, lo, upper, record):
    """Check the excess-price dual at all coordinates and then its intercept."""
    a, original = data[3:]
    values = [(key, str(value)) for key, value in sorted(c.items())]
    assert sha256(json.dumps(values).encode()).hexdigest() == record["coefficients_sha256"]
    assert len(c) == 142 and all(x >= 0 for x in c.values())
    ratio = Q(record["excess_multiplier"])
    assert ratio >= 0
    total = ratio*(upper-Q(1, 10**9))
    intercept = Q()
    tight = False
    for key, amount in c.items():
        w = original[key]*(1-P if key[1] else 1)
        cost = amount*(1-lo if key[1] else 1)
        assert cost >= ratio*w
        tight |= cost == ratio*w
        k, r = 0, a[key]
        assert 0 < r <= P*P
        while r <= P:
            k += 1
            r /= P
        assert k >= 2 and P < r <= 1
        total += cost*r*lo**k-ratio*w*a[key]
        intercept += cost*r*lo**k
    assert tight and total > 1 and (total*10**12)//1 == record["floor_1e12"]
    assert (intercept*10**12)//1 == record["tube_floor_1e12"]


def check(path, root):
    doc = json.loads(path.read_bytes())
    assert doc["method"] == "site-triangle-exact-selector-limit-v1" and doc["verified"] is True
    assert doc["mask"] == MASK and doc["family"] == "T" and doc["mode"] == "site" and doc["rate_scale"] == 3
    assert doc["physical_bound"] is False and doc["test_endpoint_gt"] == "19/5"
    assert doc["scope"] == "last triangular-reached-parents-v4 comparison, exact selectors, finite downward powers"
    assert doc["reference_occupation"] == str(P) and Q(doc["replay_error_lt"]) == Q(1, 10**9)
    assert doc["sources"] == PIN
    data = []
    for name, digest in [*PIN.items(), (BRIDGES, BRIDGES_SHA)]:
        buf = (root/name).read_bytes()
        assert sha256(buf).hexdigest() == digest
        data.append(json.loads(buf))
    window, raw, tubes, replay, certificate = data
    outside(doc, window)
    rec, = raw["results"].values()
    assert Q(rec["q"]) == Q(43, 40) and Q(rec["p"]) == Q(tubes["p"]) == P
    assert tubes["scale"] == 2**128 and len(tubes["selectors"]) == 568
    assert replay["grid"] == 2**96 and replay["weight_grid"] == 2**64 and replay["verified"] is True
    assert replay["max_states"] == 26_000_000 and len(replay["checks"]) == 572
    # Coarser, uniform upper bound for the total rounding error.
    assert Q(150, 2**64)+Q(400*26_000_000*8*10_000, 2**96) < Q(1, 10**9)
    rows = []
    for i, count in enumerate(TYPES):
        items = [item for item in tubes["selectors"] if item["entrance"] == [0, count]]
        rows.append(geometry(certificate["T"]["bridges"][i], count, items, rec))
    assert len(doc["cells"]) == 5
    prev = Q("0.4053")
    for cell in doc["cells"]:
        l, h, e, q = (Q(cell[key]) for key in ("lo", "hi", "power", "q"))
        assert prev == l < h <= Q("0.415") and h**e.numerator < Q("0.4053")**e.denominator
        assert e >= 1 and 3*e*log_hi(q) < Q(5, 19)
        v = list(map(Q, cell["vector"]))
        assert len(v) == len(cell["rows"]) == 4 and min(v) > 0
        for i, row in enumerate(rows):
            record = replay["checks"][i]
            assert record["upper"] and 0 < record["peak"] <= 26_000_000
            assert len(cell["rows"][i]) == 2
            for k, saved in enumerate(cell["rows"][i]):
                form = coefficients(row, k, i, l, h, q, v)
                test_row(form, row, l, Q(record["num"], 2**96), saved)
        prev = h
    assert prev == Q("0.415")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("--root", type=Path, default=Path("results/followup_a100"))
    args = parser.parse_args()
    check(args.record, args.root)
    print("Verified 40 forms, 5680 selector coefficients; test endpoint > 19/5, no physical lower bound.")
    print("SHA256", sha256(args.record.read_bytes()).hexdigest())
