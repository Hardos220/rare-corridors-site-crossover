"""Limit of the short T v4 comparison even with exact selector probabilities.

Only the sufficient test is obstructed. The physical a* is not bounded
below by this endpoint. See Section 6.39 of the certificate report.
"""
import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path

import site_exit_replay as exits
from site_certificate_crosscheck import read
from site_triangle_obstruction_check import TYPES, R, contacts, near, row_data

ROOT = Path("results/followup_a100")
WINDOW = "bk_v2/cover/quotient_window_h15_t11.json"
RAW = "8345/out/T404_s9.json"
TUBES = "8343/out/T404_l9.json"
REPLAY = "8447/out/check_T404_r9.json"
SOURCES = {
    WINDOW: "6bd22a536ea19c613dc64d3e4548cb8103d73c7b549640be955b0fe2aea6708e",
    RAW: "003002284e8d9e104512bca60d4d0a6585b265eda3a52b605a19db0e9ba406e7",
    TUBES: "aaf77265807b314ce0e42545fd36f263abd8c1bb51b20507e3667f06e97b90fe",
    REPLAY: "736be69f42e40ce218ca64997e05035ebf55093ef662fb6635c7d8ce54f9ac5d",
}
ENDPOINT = F(19, 5)
FLOOR = F(4053, 10000)
LAST = F(83, 200)
ROUNDING = F(1, 10**9)
# Right endpoint and power in units of 10^-4; tilt in units of 10^-6.
PROBES = (
    (4060, 10020, 1091490, (100000, 87749, 60941, 46869)),
    (4070, 10047, 1091233, (100000, 87749, 60941, 46869)),
    (4090, 10102, 1090715, (100000, 87800, 61099, 47079)),
    (4120, 10185, 1089943, (100000, 87879, 61342, 47400)),
    (4150, 10269, 1089176, (100000, 87976, 61620, 47759)),
)


def exp_lower(x):
    assert 0 < x < 1
    return sum(x**j/factorial(j) for j in range(11))


def exterior(window):
    """The saved quotient factors, including T, already refer to a whole B step."""
    assert window["verified"] is True and window["quotients"] == {"H": 15, "T": 11}
    data = window["spectral_per_B"]
    p, r, u = F(1183, 2000), F(2957, 5000), 1-FLOOR
    a, b = F(data[str(p)][0]), F(data[str(r)][1])
    assert u-p == 32*(p-r) and 0 < b < a < 1
    h = a*(a/b)**32*min(u/p*(r/p)**32, (1-u)/(1-p)*((1-r)/(1-p))**32)**30
    t = F(data[str(LAST)][0])
    cap = F(10269, 10000)
    assert LAST**cap.numerator <= FLOOR**cap.denominator
    assert 0 < h < 1 and 1/h < exp_lower(1/ENDPOINT)
    assert 0 < t < 1 and 1/t < exp_lower(1/(ENDPOINT*cap))
    return {"H_secant_exponent": 32, "H_survival_gt_or_equal": str(h),
            "T_survival_gt_or_equal": str(t), "T_power_cap": str(cap)}


def lower_total(check, probabilities, weights, vertices):
    """Charge all roundings in the independent upper replay against its result."""
    assert check["upper"] is True and 0 < check["peak"] <= 26_000_000
    count = len(probabilities)
    assert count == len(weights) == 142 and 0 < vertices <= 400
    assert min(weights.values()) > 0 and max(weights.values()) < 32
    # Unselected errors can feed all remaining queries, selected errors
    # can reach the answer just once. Allow 64 per query for rounded prices.
    error = F(count, exits.WEIGHT) + F(4*vertices*check["peak"]*(1+64*count), exits.GRID)
    assert error < ROUNDING
    return F(check["num"], exits.GRID)-ROUNDING


def price_forms(ends, links, alternate, lo, hi, q, vector, i):
    """Form both tangent comparisons, keeping each fan at its generating height."""
    def price(z, parent):
        j = TYPES.index([0, parent[2]-z[2]])
        return q**z[2]*vector[j]/vector[i]

    def pair(z, a, b, *, split=False):
        both = lo*(price(a, z)+price(b, z))
        values = [] if split else [both]
        for x, y in ((a, b), (b, a)):
            outer = near(x)-near(z)-{z}
            common, = outer & near(y)
            far, = outer-near(common)-{common}
            values.append(both-hi**2*lo*price(x, z)+lo**4*(1-hi if split else 1)*price(far, x))
        return min(values)

    def fan(row, z, debit):
        w = links[z]
        assert z in alternate and alternate[z] == 3 and ends[w][1] == ends[z][0]
        assert debit >= 0
        value = debit*hi/2
        row[z, 1] -= value
        row[w, 0] -= value
        row[w, 1] -= value
        row[z, 0] += value

    assert 0 < lo < hi < F(1, 2) and lo**3 > hi**5 and q > 1
    assert len(set(links.values())) == len(links) == 67 and len(alternate) == 62
    forms = defaultdict(F), defaultdict(F)
    for z, parents in ends.items():
        row = defaultdict(F)
        u = parents[0]
        unit = price(z, u)
        if z in links:
            w = links[z]
            assert ends[w][1] == u
            ring = near(z)-near(u)-{u}
            a, = near(w) & ring
            b, = near(a) & ring
            c, = ring-{a, b}
            assert c in near(b)
            first = min(lo*(1-hi**2)*unit, lo*(1-hi)*(pair(z, b, c)+lo**2*price(c, z)))
            first *= 1-hi**4-(1-lo)*hi**5
            second = (1-hi**3)*pair(z, b, c, split=True)
            second += lo*price(c, z)*((1-hi)*(lo**3-hi**5)+lo*(1-hi**3))
            fee = min(first, lo*(1-hi)*second)
            saving = F()
            if w in links:
                branch = min(unit, lo*(price(b, z)+price(c, z)))
                saving = (1-hi)*(hi**2*unit-(1-hi)*(lo**2-hi**5)*branch)
                fan(row, w, saving+hi*fee)
            assert 0 <= saving < (1-hi)*unit and fee > 0
            row[z, 0] += (1-hi)*unit-saving
            row[w, 1] += fee+saving
        else:
            row[z, 0] += unit
        if len(parents) == 2:
            t = parents[1]
            cost = price(z, t)
            row[z, 1] += cost
            if z in alternate:
                a, b = near(z)-near(t)-{links[z], t}
                fan(row, z, cost-(1-hi)*min(cost, pair(z, a, b)))
        slope = z[2]-4
        assert slope >= -26
        for key, value in row.items():
            forms[0][key] += value
            forms[1][key] += value*(1+F(slope, 26) if slope > 0 else 0)
    return forms


def growth(a, lo):
    """Integer power gain at the tube bound; unit slope on the excess."""
    assert 0 < a <= R**2 and R <= lo <= LAST
    k = 2
    while a <= R**(k+1):
        k += 1
    return a*(lo/R)**k


def charge_floor(form, probabilities, weights, lower, lo):
    assert form.keys() == probabilities.keys() == weights.keys() and min(form.values()) >= 0
    residual = lower-sum(w*probabilities[key]*(1-R)**key[1] for key, w in weights.items())
    assert residual > 0
    base = sum(c*growth(probabilities[key], lo)*(1-lo)**key[1] for key, c in form.items())
    ratio = min(c/weights[key]*((1-lo)/(1-R))**key[1] for key, c in form.items())
    bound = base+ratio*residual
    assert bound > 1, f"inconclusive exact-selector comparison: {float(bound)}"
    values = [(key, str(form[key])) for key in sorted(form)]
    return {"coefficients_sha256": sha256(json.dumps(values).encode("ascii")).hexdigest(),
            "floor_1e12": (bound*10**12)//1, "tube_floor_1e12": (base*10**12)//1,
            "excess_multiplier": str(ratio)}


def verify(root=ROOT):
    data = {name: read(root/name, digest) for name, digest in SOURCES.items()}
    for job in (8343, 8345, 8447):
        assert json.loads((root/str(job)/"exit.json").read_bytes())["exit_code"] == 0
    reports = exits.replay(root/RAW, root/TUBES, None, root/REPLAY, 26_000_000, check=True)
    assert reports["verified"] is True and len(reports["checks"]) == 572
    rec, = data[RAW]["results"].values()
    assert F(rec["p"]) == R and reports["mask"] == [9, -10, 15]
    assert reports["family"] == "T" and rec["rate_scale"] == 3 and data[TUBES]["width"] == 10
    assert [row["entrance"] for row in rec["rows"]] == TYPES
    rows = []
    for i in range(4):
        inside, ends, prob, cost, _ = row_data(rec, data[TUBES], i)
        lower = lower_total(reports["checks"][i], prob, cost, len(inside))
        rows.append((ends, *contacts(inside, ends), prob, cost, lower))
    lo, cells = FLOOR, []
    for end, power, tilt, v in PROBES:
        hi, e, q = F(end, 10000), F(power, 10000), F(tilt, 10**6)
        assert R < lo < hi <= LAST and e >= 1 and hi**e.numerator <= FLOOR**e.denominator
        assert 1 < q**3 < exp_lower(1/(ENDPOINT*e)) and len(v) == 4 and min(v) > 0
        checks = []
        for i, (ends, arcs, alts, prob, cost, lower) in enumerate(rows):
            forms = price_forms(ends, arcs, alts, lo, hi, q, v, i)
            checks.append([charge_floor(f, prob, cost, lower, lo) for f in forms])
        cells.append({"lo": str(lo), "hi": str(hi), "power": str(e), "q": str(q),
                      "vector": list(v), "rows": checks})
        lo = hi
    assert lo == LAST
    return {"method": "site-triangle-exact-selector-limit-v1", "verified": True, "mode": "site",
            "scope": "last triangular-reached-parents-v4 comparison, exact selectors, finite downward powers",
            "physical_bound": False, "mask": reports["mask"], "family": "T", "rate_scale": 3,
            "reference_occupation": str(R), "replay_error_lt": str(ROUNDING), "sources": SOURCES,
            "exterior": exterior(data[WINDOW]), "cells": cells, "test_endpoint_gt": str(ENDPOINT),
            "width_with_H15_T11_gt": str(ENDPOINT-F(data[WINDOW]["quotient_optimum_lt"]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    dest = parser.add_mutually_exclusive_group(required=True)
    dest.add_argument("--out", type=Path)
    dest.add_argument("--check", type=Path)
    args = parser.parse_args()
    result = verify(args.root)
    path = args.out or args.check
    if args.out and not path.exists():
        exits.write_record(path, result)
    assert result == json.loads(path.read_bytes())
    for cell in result["cells"]:
        print(cell["lo"], cell["hi"], *(min(row[j]["floor_1e12"] for row in cell["rows"]) for j in (0, 1)))
    print("Test endpoint >", result["test_endpoint_gt"], "(no physical lower bound)")
    print("SHA256", sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
