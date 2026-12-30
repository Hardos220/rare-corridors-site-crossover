"""Standard-library replay of the H two-bit comparison and its complementary T row.

Run without -O. In addition to the new witness this rechecks the source
certificate, including the lower endpoint and both signs.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
import sys

import site_certificate_crosscheck as base


@lru_cache(maxsize=16)
def exterior_rows(d, s):
    """Flood all interior states and list the actual joint exterior patterns."""
    assert d in (1, 2) and 0 < s < 1
    n = 8+int(d == 1)
    a, b = s.numerator, s.denominator-s.numerator
    layers = [a**i*b**(9-i) for i in range(10)]
    distribution = []
    for hist in base.five_histograms(d):
        mass = [0]*32
        for ix, count in hist:
            mass[ix//10] += count*layers[ix % 10]
        middle = sum(p for j, p in enumerate(mass) if j & 4)
        left = sum(p for j, p in enumerate(mass) if j & 2)
        right = sum(p for j, p in enumerate(mass) if j & 8)
        assert middle > 0
        extra = s**3*(d*left+2*right)/10
        distribution.append((middle, extra, tuple((j, m) for j, m in enumerate(mass) if j & 4 and m)))
    unit = s.denominator**n
    # Index bits on the exterior path consecutively, omitting its centre.
    # Bit 8, when present, belongs to the resampled parent on the right.
    patterns = []
    for mask in range(1 << n):
        l, r = (mask >> 3) & 1, (mask >> 4) & 1
        x, y = (mask >> 2) & 1, (mask >> (8 if d == 1 else 5)) & 1
        k = mask.bit_count()
        mass = a**k*b**(n-k)
        price = [0]*32
        for j in range(32):
            count = 1
            if j & 2 and (mask & 15) >> d == (1 << (4-d))-1:
                count += 1+int(bool(j & 1) and (mask & 15) == 15)
            if j & 8 and (mask >> 4) & ((1 << d)-1) == (1 << d)-1:
                count += 1+int(bool(j & 16) and (mask >> 4) & 15 == 15)
            price[j] = mass*(6//min(3, count))
        patterns.append((mass, l, r, x, y, price))
    out = {None: ((F(1), F(), F(), F(), F()), max(t/m for m, t, _ in distribution))}
    monotone = [i for i in range(16) if all(i >> k & 1 <= i >> (k | bit) & 1
                for k in range(4) for bit in (1, 2))]
    assert len(monotone) == 6
    for u in monotone:
        for v in monotone:
            if u == v == 0:
                continue
            hit = lsum = rsum = closed_l = closed_r = 0
            charge = [0]*32
            for mass, l, r, x, y, price in patterns:
                a1 = l & (u >> (2*y+x))
                b1 = r & (v >> (2*y+x))
                if not a1 and not b1:
                    continue
                hit += mass
                lsum += mass*a1
                rsum += mass*b1
                if not x:
                    closed_l += mass*a1
                if not y:
                    closed_r += mass*b1
                for j in range(32):
                    if d == 1 and j & 8 and not ((l & (u >> x)) or (r & (v >> x))):
                        continue
                    charge[j] += price[j]
            coeff = (F(hit, unit), F(lsum, unit), F(rsum, unit),
                     F(closed_l, unit)/(1-s), F(closed_r, unit)/(1-s))
            value = max((6*hit*t+sum(charge[j]*count for j, count in dist))/(6*unit*m)
                        for m, t, dist in distribution)
            out[u, v] = coeff, value
    assert len(out) == 36
    return out


def verify_table(d, s, vector):
    assert len(vector) == 5 and min(vector) >= 0
    for coefficients, required in exterior_rows(d, s).values():
        assert sum(a*b for a, b in zip(vector, coefficients, strict=True)) >= required


def h_rows(r, tube, move):
    """Compute clipped old prices, then deduct only nonnegative improvements."""
    p, q, s, e = map(F, (r["p"], r["q"], move["exit_occupation"], move["exponent"]))
    assert 0 < s < p < 1 and 1 <= e <= 2 and base.dyadic_floor(p, e) >= s
    assert move["grid"] == 1 << 96 and r["scale"] == tube["scale"] == base.S
    assert r["rate_scale"] == 1 and tube["family"] == "H" and F(tube["p"]) == p
    assert tube["complete"] and tube["frontier_pruning"] == "none"
    w = move["selector_witness"]
    x, tilt = w["multiplier"], F(w["tilt"])
    assert tilt == q*F(w["ratio"]) > 1
    # The common checker verifies the complete geometry, including all
    # directed arcs and dual relations, and recomputes the old charge.
    skeleton = dict(tube, p=str(s), selectors=[dict(item, num=0) for item in tube["selectors"]])
    info = dict(kind="reweighted", proof=dict(
        bridges=move["bridges"], remainder_rule="max-over-selectors-v1",
        overlap_rule="contact-branch-caps-v1", ratio="1", tilt=str(tilt),
        parent_dual=w["parent_dual"], multiplier=x, one_step_verified=False,
        saved_lower=["0"]*4, row_upper=["0"]*4, remainder=["0"]*4))
    prices = []
    shifted = dict(r, p=str(s), q=str(tilt), verified=False)
    base.row_proof("H", shifted, info, [F()]*4, charge_plan=(skeleton, prices))
    types = [tuple(row["entrance"]) for row in r["rows"]]
    raw = list(map(F, r["factors"]))
    weights = [a*b for a, b in zip(raw, x, strict=True)]
    table = {k: tuple(map(F, v)) for k, v in w["gate_prices"].items()}
    seen = set()
    rows = []
    assert len(move["chords"]) == len(move["bridges"]) == 4
    for i, row in enumerate(r["rows"]):
        items = [v for v in tube["selectors"] if v["entrance"] == row["entrance"]]
        pos = {tuple(item["site"]): j for j, item in enumerate(items)}
        assert len(pos) == len(items)
        plan = move["bridges"][i]
        inside, _ = base.support("H", r, row, full=True)
        credits = {(tuple(z), tuple(y)): F(c) for z, y, c in plan["joint"]}
        sites = base.five_sites(plan, inside, tuple(row["root_vertex"]), credits)
        for z, (d, _, right, first, further) in sites.items():
            k = pos[z]
            j = types.index(tuple(items[k]["target"]))
            g = f"{d}:{j}"
            if g not in seen:
                verify_table(d, s, table[g])
                seen.add(g)
            # Check both second sites, including the possible parent, in
            # the concrete graph. Neither can be a first bit or a deletion
            # from the preceding entrance at z.
            u = tuple(items[k]["parent"])
            second = []
            obj = [F(1)]
            for y, (far, prev) in zip(first, further, strict=True):
                assert y == prev
                t, = base.neighbours("H", y)-{z, far}
                second.append(t)
                idx = types.index((y[0], z[2]-y[2]))
                obj.append(s*tilt**(y[2]-z[2])*weights[idx]/weights[j])
            assert len(set((*first, *second, z))) == 5
            assert not (set(second) & (base.neighbours("H", u) | {u}))
            if d == 1:
                assert second[1] == tuple(items[pos[right]]["parent"])
            for far, y in further:
                idx = types.index((far[0], y[2]-far[2]))
                obj.append(s*s*tilt**(far[2]-z[2])*weights[idx]/weights[j])
            old = base.branch_price(base.five_costs(d, s)[2], d, s, *obj[1:])
            new = sum(a*b for a, b in zip(table[g], obj, strict=True))
            delta = max(F(), old-new)*tilt**z[2]*weights[j]/weights[i]
            prices[i][k] = max(F(), prices[i][k]-delta)
        fixed = []
        rem = F(row["weight_upper_num"], base.S)
        for item in items:
            assert item["closed"] is None and 0 <= item["num"] <= base.S
            j = types.index(tuple(item["target"]))
            factor = q**item["site"][2]*raw[j]/raw[i]
            m = F(item["num"], base.S)
            fixed.append((factor, m))
            rem -= factor*m
        assert rem >= 0
        total, peak = F(), F()
        for (factor, m), line, price in zip(fixed, move["chords"][i], prices[i], strict=True):
            a, b = base.check_chord(line, m, rem, factor, p, s, False, e)
            total += a*price
            peak = max(peak, b*price/factor)
        rows.append(total+rem*peak)
    assert set(table) == seen and rows == list(map(F, w["row_upper"])) and max(rows) < 1
    return tilt


def verify(doc):
    assert doc["method"] == "site-two-bit-gate-v1" and doc["verified"] is True
    verify_bracket(doc, h_rows)


def verify_bracket(doc, check_h, check_t=None):
    """Check the unchanged bracket, T probe and complementary rate conversion."""
    parent = base.read(doc["certificate"], doc["certificate_sha256"])
    base.main(doc["certificate"])
    coeff = parent["a_star"]
    assert parent["branch_caps"] and doc["p_star"] == parent["p_star"]
    assert doc["a_star"]["lower"] == coeff["lower"]
    h, t = doc["H"], doc["T"]
    assert F(h["exit_occupation"])+F(t["exit_occupation"]) == 1
    rates = {}
    for f, move in (("H", h), ("T", t)):
        name = coeff["upper_sources"][f]
        info = parent["sources"][name]
        assert info["family"] == f and info["kind"] == "reweighted"
        r, = base.read(name, info["sha256"])["results"].values()
        if f == "H":
            proof = info["proof"]
            rates[f] = check_h(r, base.read(proof["tubes"], proof["tubes_sha256"]), move)
        elif check_t is not None:
            rates[f] = check_t(r, move)**3
        else:
            assert F(r["p"]) < F(move["exit_occupation"]) < F(1, 2) and "tube_transfer" in move
            rows = [F(v["weight_upper_num"], base.S) for v in r["rows"]]
            rates[f] = base.row_proof(f, r, info, rows, move)**3
    rate = min(rates.values())
    assert doc["a_star"]["upper_exact"] == f"1/log({rate})"
    assert F(coeff["lower"]) < F(doc["a_star"]["upper"]) < F(coeff["upper"])
    with localcontext() as ctx:
        ctx.prec = 75
        value = 1/(Decimal(rate.numerator)/Decimal(rate.denominator)).ln()
        assert 0 < Decimal(doc["a_star"]["upper"])-value <= Decimal("1e-12")
    print("independent exterior check: a* upper", value)


if __name__ == "__main__":
    verify(json.loads(Path(sys.argv[1]).read_bytes()))
