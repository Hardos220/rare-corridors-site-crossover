"""Arithmetic replay of the finite T test obstruction, with no row generator.

Use the standard-library plane checker for the mask only. Derive the
directed contacts, costs and shadow masses from the actual sites.
"""
import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from site_certificate_crosscheck import S, neighbours, read, support

TYPES = [[0, -2], [0, -1], [0, 1], [0, 2]]
P, R = F(201, 500), F(101, 250)


def near(v):
    return neighbours("T", v)


def contacts(inside, ends):
    """Find all one-edge routes and the interior alternate to the next parent."""
    links, alternates = {}, {}
    for w in sorted(ends):
        x = ends[w][0]
        candidates = [z for z in near(w) & ends.keys() if z[2] < w[2] and z not in near(x)
                      and ends[z][0] in near(x) and z not in links]
        if not candidates:
            continue
        z = min(candidates)
        u = ends[z][0]
        assert ends[w] == [x, u]
        links[z] = w
        if len(ends[z]) == 1:
            continue
        other = ends[z][1]
        layer = {other}
        for step in range(1, 4):
            layer |= set().union(*(near(t) for t in layer)) & (inside-{u})
            if x in layer:
                assert step == 3 and len(near(u) & inside) == 4
                alternates[z] = step
                break
    assert len(links) == 67 and len(alternates) == 62
    assert sum(w in links for w in links.values()) == 61
    return links, alternates


def row_data(exits, tube, i):
    row = exits["rows"][i]
    inside, ends = support("T", exits, row, full=True)
    q, p = F(exits["q"]), F(exits["p"])
    v = list(map(F, exits["factors"]))
    costs, probs = {}, {}
    capacity = F()
    for item in tube["selectors"]:
        if item["entrance"] != TYPES[i]:
            continue
        z, u = tuple(item["site"]), tuple(item["parent"])
        j = ends[z].index(u)
        c = ends[z][0] if j else None
        assert item["closed"] == (list(c) if c else None)
        assert item["target"] == [0, u[2]-z[2]] and (z, j) not in probs
        price = q**z[2]*v[TYPES.index(item["target"])]/v[i]
        a = F(item["num"], S)
        assert 0 < a <= p**2 and price > 0
        probs[z, j] = a
        costs[z, j] = price
        if p == R:
            # Lower-bound the capacity of each endpoint layer sum with
            # one fixed two-edge path from each endpoint, away from c.
            balls = []
            for start in ((0, 0, 0), u):
                b = {start}
                for _ in range(2):
                    b |= set().union(*(near(t) for t in b)) & (inside-{c})
                assert b - near(start) - {start}
                balls.append(b)
            assert balls[0].isdisjoint(balls[1])
            capacity += price*p**6*(1-p if c else 1)
    assert set(probs) == {(z, j) for z in ends for j in range(len(ends[z]))}
    rem = F(row["weight_upper_num"], S)-sum(costs[z, j]*a*(1-p if j else 1)
                                           for (z, j), a in probs.items())
    assert rem > 0 and (p != R or rem <= capacity)
    return inside, ends, probs, costs, rem


def direction(ends, links, low, high, l, h, scale):
    a, u, x = low[2:]
    b, v, y = high[2:]
    if l >= R:
        a, u, x = b, v, y
    reach = {}
    for z, (parent, *_) in ends.items():
        assert reach.setdefault(parent, a[z, 0]) == a[z, 0]
    for z, w in links.items():
        left, right = reach[ends[z][0]], reach[ends[w][0]]
        assert left >= h*right and right >= h*left
    m = {}
    for z, (parent, *other) in ends.items():
        first = reach[parent]
        m[z, 0] = first
        if not other:
            continue
        second = min(a[z, 1], first/h)*(1-h)
        if other[0] in reach:
            t = reach[other[0]]
            second = min(second, t*(1-h), t-h*first)
            for s in (l, h):
                assert min(t-s*first, first-s*t, t*(1-s)-second, first*(1-s)-s*second,
                           t-s*first-second, s*first-t+(1+s)*second) >= 0
        m[z, 1] = second
    assert scale > 0 and min(m.values()) > 0
    m = {k: n*scale for k, n in m.items()}
    total = F()
    for k, n in m.items():
        known = min(a[k]*(1-P if k[1] else 1), b[k]*(1-R if k[1] else 1))
        total += max(0, n-known)*max(u[k], v[k])
    assert total <= min(x, y)
    return m, {k: t*scale for k, t in reach.items()}


def price_row(ends, links, alternates, m, reach, l, h, q, v, i, *, joint=False):
    def price(z, u):
        return q**z[2]*v[TYPES.index([0, u[2]-z[2]])]/v[i]

    def union(z, a, b, *, split=False):
        c = l*(price(a, z)+price(b, z))
        values = [] if split else [c]
        for t, other in ((a, b), (b, a)):
            external = near(t)-near(z)-{z}
            common, = external & near(other)
            far, = external-near(common)-{common}
            values.append(c-h*h*l*price(t, z)+l**4*(1-h if split else 1)*price(far, t))
        return min(values)

    terms = []
    for z, parents in ends.items():
        u = parents[0]
        amount = price(z, u)*m[z, 0]
        if z in links:
            w = links[z]
            rest = near(z)-near(u)-{u}
            a, = near(w) & rest
            b, = near(a) & rest
            c, = rest-{a, b}
            assert c in near(b)
            jump = h**alternates[w] if w in links and w in alternates else F()
            ready = h+(1-h)*jump if w in links else F()
            open_mass = m[w, 1]*(1-h*jump)
            if joint and w in links:
                r = links[w]
                assert alternates[w] == 3 and ends[r][1] == ends[w][0]
                x, y, e = m[w, 0], m[r, 0], m[w, 1]
                assert 0 < e <= (1-h)*m[z, 0] and m[z, 0]+y >= h*x
                fan = e+m[r, 1]+h*y-(1-h+h*h)*x-(1-h)*m[z, 0]
                paired = max(e*h**3, fan)
                assert paired <= e
                ready = 1-(e-paired)/m[z, 0]
                open_mass = e-h*paired
            branch = min(price(z, u), l*(price(b, z)+price(c, z)))
            amount = (1-h)*m[z, 0]*(
                (1-ready*h*h)*price(z, u)+ready*(1-h)*(l*l-h**5)*branch)
            old = min(l*(1-h*h)*price(z, u),
                      l*(1-h)*(union(z, b, c)+l*l*price(c, z)))
            old *= 1-h**4-(1-l)*h**5
            pair = (1-h**3)*union(z, b, c, split=True)
            pair += l*price(c, z)*((1-h)*(l**3-h**5)+l*(1-h**3))
            amount += open_mass*min(old, l*(1-h)*pair)
        if len(parents) == 2:
            t = parents[1]
            weight = price(z, t)
            debit = F()
            if z in alternates:
                w = links[z]
                e = m[z, 1]+m[w, 0]+m[w, 1]-m[z, 0]
                b = reach[t]+m[w, 0]-h*m[z, 0]
                j = max(F(), e*h**3/(1+h*h), e-(1-h)*b)
                assert b >= 0 and j <= m[z, 1]
                a, b = near(z)-near(t)-{w, t}
                debit = j*(weight-(1-h)*min(weight, union(z, a, b)))
            amount += weight*m[z, 1]-debit
        assert amount >= 0
        terms.append((amount, z[2]-4))
    return sum(c for c, _ in terms), sum(c*d for c, d in terms)


def check_endpoint(q, value):
    """Enclose 3 log(q) by positive rational terms and a geometric tail."""
    x = (q-1)/(q+1)
    assert 0 < x < 1
    lower = 6*sum(x**k/k for k in range(1, 25, 2))
    upper = lower+6*x**25/(25*(1-x*x))
    a = F(value)
    assert a > 0 and (10**12*a).denominator == 1
    assert a*upper < 1 < (a+F(1, 10**12))*lower


def check_extra(budget, tube, cells, data, *, index=1):
    """Check the second constraint on the same direction, including zero prices."""
    plan, report = [read(src["path"], src["sha256"]) for src in budget["sources"]]
    assert report["plan_sha256"] == budget["sources"][0]["sha256"]
    assert report["method"] == "site-priced-exit-v1" and report["engine"] == "integer"
    assert report["scale"] == 2**96 and report["complete"] is True and report["frontier_pruning"] == "none"
    assert report["mode"] == "site" and report["rate_scale"] == 3
    assert plan["family"] == report["family"] == "T" and plan["mask"] == report["mask"] == tube["mask"]
    assert F(plan["p"]) == F(report["p"]) == R and plan["tilt"] == report["tilt"]
    assert 1 <= index < len(cells) and F(cells[1]["lo"]) == R
    cell = cells[index]
    for key, saved, trial, row, joined in zip(TYPES, report["rows"], budget["rows"], cell["rows"],
                                              zip(*data, strict=True), strict=True):
        left, right = joined
        _, ends, high, _, _ = right
        links, _ = contacts(right[0], ends)
        m, _ = direction(ends, links, left, right, F(cell["lo"]), F(cell["hi"]), F(row["scale"]))
        observed = F(saved["upper_num"], 2**96)
        assert saved["entrance"] == key and observed > 0
        known = spent = capacity = F()
        encoded = []
        items = [a for a in tube["selectors"] if a["entrance"] == key]
        for item, price in zip(items, trial["prices"], strict=True):
            z, u, c, target = (None if item[k] is None else tuple(item[k])
                               for k in ("site", "parent", "closed", "target"))
            w = F(price)
            assert w >= 0
            encoded.append(((z, u, c, target), str(w)))
            k = z, ends[z].index(u)
            fixed = high[k]*(1-R if c else 1)
            known += w*fixed
            spent += w*max(0, m[k]-fixed)
            # row_data already checked both endpoint paths.
            capacity += w*R**6*(1-R if c else 1)
        assert len(encoded) == saved["selectors"]
        assert sha256(repr(encoded).encode("ascii")).hexdigest() == saved["prices_sha256"]
        assert 0 < known and observed/known == F(trial["ratio"]) >= F(row["scale"]) > 1
        assert spent <= observed-known <= capacity


def endpoint_factor(cell):
    """Check a common gain before maximizing the residual cost."""
    if "endpoint_gain" not in cell:
        return F(1)
    lo, hi = F(cell["lo"]), F(cell["hi"])
    factor = F(cell["endpoint_gain"])
    assert R < lo < hi <= F(1, 2)
    assert factor == lo/R and lo**2*(1-lo) >= factor*R**2*(1-R)
    return factor


def check(doc):
    assert doc["method"] == "site-triangular-row-obstruction-v1" and doc["verified"] is True
    joint = doc["rule"] == "triangular-reached-parents-v4"
    assert (joint or doc["rule"] == "triangular-two-contacts-v3") and doc["mask"] == [9, -10, 15]
    assert doc["family"] == "T" and doc["mode"] == "site" and doc["scale"] == 3
    scope = ("T402/T404 same-mask Young test, T404 unchanged or transported upwards "
             "by a single tube or increasing tube tails; one-step row maximum only")
    if "extra_budget" in doc:
        scope += "; includes all raw/charged T404 mixtures in the increasing-tail test"
    assert doc["scope"] == scope
    assert len(doc["sources"]) == 4
    files = [read(r["path"], r["sha256"]) for r in doc["sources"]]
    data = []
    for p, d, tubes in zip((P, R), files[::2], files[1::2], strict=True):
        rec, = d["results"].values()
        assert d["method"] == "site-finite-box-v2" and d["family"] == tubes["family"] == "T"
        assert F(rec["p"]) == p == F(tubes["p"]) and rec["scale"] == tubes["scale"] == S
        assert rec["exit_rule"] == tubes["exit_rule"] == "last-contact-cluster-v1"
        assert rec["complete"] is True and tubes["complete"] is True and rec["rate_scale"] == 3
        assert tubes["method"] == "site-selector-tubes-v1" and F(rec["q"]) > 1
        assert len(rec["factors"]) == 4 and min(map(F, rec["factors"])) > 0
        assert rec["frontier_pruning"] == tubes["frontier_pruning"] == "none"
        assert [r["entrance"] for r in rec["rows"]] == TYPES
        assert [rec["mask"][k] for k in ("radius", "bottom", "top")] == tubes["mask"] == doc["mask"]
        assert tubes["width"] == 10 and len(tubes["selectors"]) == 568
        data.append([row_data(rec, tubes, i) for i in range(4)])
    previous = P
    for cell in doc["intervals"]:
        l, h, q = map(F, (cell["lo"], cell["hi"], cell["q"]))
        v = list(map(F, cell["vector"]))
        assert previous == l < h <= F(1, 2) and not l < R < h
        assert q > 1 and len(v) == 4 and min(v) > 0
        gain = endpoint_factor(cell)
        for i, (left, right, row) in enumerate(zip(*data, cell["rows"], strict=True)):
            assert left[:2] == right[:2]
            inside, ends = left[:2]
            links, alts = contacts(inside, ends)
            m, reach = direction(ends, links, left, right, l, h, F(row["scale"]))
            total, slope = price_row(ends, links, alts, m, reach, l, h, q, v, i, joint=joint)
            assert 1 < gain*total == F(row["ratio"]) and 0 <= gain*slope == F(row["log_slope"])
        check_endpoint(q, cell["endpoint_must_exceed"])
        previous = h
    if "through" in doc:
        assert joint and "extra_budget" in doc and previous == F(doc["through"])
        if previous == F(52, 125):
            assert all(F(c["q"]) == F(543, 500) for c in doc["intervals"])
        else:
            assert previous == F(21, 50) and len(doc["intervals"]) == 3
    else:
        assert previous == F(409, 1000)
    if "extra_budget" in doc:
        assert len(doc["intervals"]) >= 2
        for index in range(1, len(doc["intervals"])):
            check_extra(doc["extra_budget"], files[3], doc["intervals"], data, index=index)


if __name__ == "__main__":
    check(json.loads(Path(sys.argv[1]).read_bytes()))
    print("Independent T pricing obstruction verified (finite test only).")
