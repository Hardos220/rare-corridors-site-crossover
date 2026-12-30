"""Transport a strict plane sign a short distance in occupation.

For an exit row retain only its total upper bound and its pointwise
maximum. Split the product law at a binomial quantile. On the cover use
a large-deviation cut for the total number of open sites in n periods.
All comparisons are rational. See reports/site_crossover_certificate.md.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
import json
from pathlib import Path

from plane_rate_summary import checked_exit, lifted_tilt, validate_exit_record
from site_exit_tubes import selectors, test_ratio
from site_induced_exit import CLUSTER_RULE, RULE, entrance_types, row_graph
from site_strip_certify import SCALE


def binomial_terms(n, p, stop=0):
    """Numerators for P_p(M=j), j=n,...,stop, over p.denominator**n."""
    if not (0 < p < 1 and 0 <= stop <= n):
        raise ValueError("invalid binomial parameters")
    a, b = p.numerator, p.denominator-p.numerator
    term = a**n
    for j in range(n, stop-1, -1):
        yield j, term
        term = term*j*b // ((n-j+1)*a)


def split(n, p, bound, maximum):
    """Worst permitted fraction of the cutoff layer for 0 <= Y <= maximum."""
    if not (bound > 0 and maximum > 0):
        raise ValueError("positive row bound and maximum required")
    fraction = min(Q(1), bound/maximum)
    target = fraction.numerator * p.denominator**n
    tail = 0
    for j, term in binomial_terms(n, p):
        if (tail+term)*fraction.denominator >= target:
            return j, Q(target-tail*fraction.denominator, term*fraction.denominator)
        tail += term
    raise ArithmeticError("missing binomial cutoff")


def transported_row(n, p, maximum, cutoff, portion):
    """Weight the upper layers and the specified fraction at the cutoff."""
    if not 0 <= portion <= 1:
        raise ValueError("invalid fractional layer")
    tail = 0
    for j, term in binomial_terms(n, p, cutoff):
        if j == cutoff:
            return maximum * (tail + portion*term) / p.denominator**n
        tail += term


def cover_cut(m, p, alpha):
    """Find b/16 opens per period above which the tail decays faster than αⁿ."""
    if m <= 0 or not 0 < p < 1 or not 0 < alpha < 1:
        raise ValueError("invalid cover data")
    size = 16*m
    for b in range(int(size*p)+1, size):
        # The 16th power of the Chernoff factor per period.
        tail = (size*p/b)**b * (size*(1-p)/(size-b))**(size-b)
        if tail < alpha**16:
            return b
    return size  # zero probability of strictly more than m opens per period


def transported_cover(m, p, alpha, target, b):
    """A lower survival factor at a smaller occupation, rounded down."""
    if not (0 < target <= p and 16*m*p < b <= 16*m):
        raise ValueError("invalid direction or cover cutoff")
    z = alpha**16 * (target/p)**b * ((1-target)/(1-p))**(16*m-b)
    # floor(2**64 * z**(1/16)) by four exact integer square roots.
    value = (z.numerator << 1024) // z.denominator
    for _ in range(4):
        value = isqrt(value)
    return Q(value, 1 << 64)


def down(x, unit=1 << 96):
    return Q(x.numerator*unit // x.denominator, unit)


@lru_cache(maxsize=128)
def powers(base):
    """Lower bounds at exponents 32,16,...,1,1/2,...,1/2²²."""
    if base <= 0:
        raise ValueError("positive base required")
    result = [down(base**(1 << k)) for k in range(5, -1, -1)]
    for _ in range(22):
        x = result[-1]
        result.append(Q(isqrt((x.numerator << 192)//x.denominator), 1 << 96))
    return tuple(result)


def cover_secant(m, p, alpha, r, beta, target):
    """Hölder lower bound from α(p) and β(r) on the same finite quotient.

    At each chosen exponent use the worse of the all-open and all-closed
    likelihood ratios. The log ratio is affine in the number of opens.
    The dyadic search only chooses a witness; no optimum is assumed.
    """
    if not (m > 0 and 0 < alpha <= 1 and 0 < beta <= 1
            and 0 < p < 1 and 0 < r < 1 and 0 < target < 1):
        raise ValueError("invalid quotient secant")
    opened = down(alpha*(target/p)**m)
    closed = down(alpha*((1-target)/(1-p))**m)
    a = powers(alpha/beta * (r/p)**m)
    b = powers(alpha/beta * ((1-r)/(1-p))**m)
    numerator = 0
    best = min(opened, closed), Q()
    opening_is_smaller = opened < closed
    for i, (u, v) in enumerate(zip(a, b, strict=True)):
        x, y = down(opened*u), down(closed*v)
        next_num = numerator + (1 << (len(a)-1-i))
        if min(x, y) > best[0]:
            best = min(x, y), Q(next_num, 1 << 22)
        if (x < y) == opening_is_smaller:
            opened, closed = x, y
            numerator = next_num
    return best


def best_secant(intervals, family, target, current, *, direct=True):
    """Compare equal geometries; an exact probe is the exponent-zero case."""
    witness = None
    for left, (f, fingerprint, p, m, alpha, _) in intervals.items():
        if family != f:
            continue
        if direct and p == target and alpha > current:
            current = alpha
            witness = dict(lower_source=left.as_posix(), upper_source=left.as_posix(),
                           exponent="0", period_sites=m, primitive=str(alpha))
        for right, (g, other, r, n, _, beta) in intervals.items():
            if (g != f or fingerprint != other or n != m or
                    (p-r)*(target-p) <= 0):
                continue
            candidate, exponent = cover_secant(m, p, alpha, r, beta, target)
            if candidate > current:
                current = candidate
                witness = dict(lower_source=left.as_posix(), upper_source=right.as_posix(),
                               exponent=str(exponent), period_sites=m, primitive=str(current))
    return current, witness


def row_cuts(family, record):
    """Recover a pointwise upper bound on each complete weighted row."""
    rule = record["exit_rule"]
    if rule != (CLUSTER_RULE if family == "T" else RULE):
        raise ValueError("occupation transfer needs single-parent entrances")
    p, q = Q(record["p"]), Q(record["q"])
    mask = tuple(record["mask"][s] for s in ("radius", "bottom", "top"))
    cell, types = entrance_types(family, rule)
    weights = dict(zip(types, map(Q, record["factors"]), strict=True))
    cuts = []
    for key, row in zip(types, record["rows"], strict=True):
        _, _, graph = row_graph(cell, types, key, *mask)
        # At most one parent is selected at each exterior site.
        contributions = {}
        for z, _, _, target in selectors(family, graph):
            w = q**z[2]*weights[target]/weights[key]
            contributions[z] = max(contributions.get(z, 0), w)
        maximum = sum(contributions.values())
        n = len(graph[0])
        cuts.append((n, maximum, *split(n, p, Q(row["weight_upper_num"], SCALE), maximum)))
    return cuts


def shifted_witness(p, s, q, scale, rho, rows, support):
    """Transfer selector lower masses and choose a tilt giving a strict sign."""
    # The only non-increasing part of a selector is the possible factor
    # 1-p for a prescribed closed site. Apply the worst loss to all terms.
    loss = (1-s)/(1-p)
    kernel = [{k: v*loss for k, v in row.items()} for row in support["kernel"]]
    rest = [Q(num, SCALE)-mass*loss for num, mass in zip(rows, support["known"], strict=True)]
    if len(rest) != len(rows) or min(rest) < 0:
        raise ValueError("inconsistent shifted selector masses")
    return separated_tilt(q, scale, rho, kernel, rest, support["caps"],
                          step_p=s if support.get("next_steps") else None)


def separated_tilt(q, scale, rho, kernel, rest, caps, *, step_p=None, parents=None, saved=None):
    """Try strictly separating tilts. Negative exit heights can favour a larger one."""
    unit = 10**7
    def attempt(ratio):
        return test_ratio(q, kernel, rest, ratio, caps=caps, step_p=step_p,
                          parents=parents, saved=saved)

    if saved is not None:
        ratio = Q(saved["ratio"])
        if (parents is None or not 0 < ratio <= 2 or (ratio*unit).denominator != 1
                or Q(saved["tilt"]) != q*ratio or (q*ratio)**scale*rho <= 1):
            raise ValueError("separating tilt mismatch")
        return attempt(ratio)
    lo, hi = 0, 2*unit
    if (2*q)**scale * rho <= 1:
        return None
    while hi-lo > 1:
        mid = (lo+hi)//2
        if (q*Q(mid, unit))**scale * rho > 1:
            hi = mid
        else:
            lo = mid
    result = attempt(Q(hi, unit))
    if result or parents is None or hi >= unit:
        return result
    # The maximum price of the residual often has a minimum close to
    # the original tilt. These probes do not assume unimodality.
    for k in dict.fromkeys([(hi+unit)//2, (3*hi+unit)//4, (hi+3*unit)//4, unit]):
        if k > hi and (result := attempt(Q(k, unit))):
            return result
    return None


def tube_cuts(p, rows, cuts, support):
    """Thin each tube event to its certified mass, then split off the residual.

    Conditioning on the two endpoints being open leaves only the other
    tube sites to transport. The independent thinning coin is never tested
    in the simulation; it exists by the verified lower bound at p.
    """
    prepared = []
    for row, (n, maximum, _, _), known, parts in zip(
            rows, cuts, support["known"], support["pieces"], strict=True):
        residual = Q(row["weight_upper_num"], SCALE)-known
        if residual < 0:
            raise ValueError("negative original remainder")
        # Every selector requires an open root, including the residual.
        cut = split(n-1, p, residual, p*maximum) if residual else (n-1, Q(0))
        local = []
        for _, num, _, size, fixed, _ in parts:
            if not 0 <= Q(num, SCALE) <= p**fixed or size < 0:
                raise ValueError("inconsistent tube endpoint mass")
            local.append(split(size, p, Q(num, SCALE), p**fixed) if num else (size, Q(0)))
        prepared.append((n-1, maximum, cut, local))
    return prepared


def tube_image(s, support, prepared):
    """Transport each known part on its own support; retain zero-mass destinations."""
    kernel, rest, records = [], [], []
    for (n, maximum, cut, local), pieces, caps in zip(
            prepared, support["pieces"], support["caps"], strict=True):
        tail = transported_row(n, s, s*maximum, *cut)
        rem = -(-tail*SCALE // 1)
        fixed_row = dict.fromkeys(caps, Q(0))
        nums = []
        for (group, _, closed, size, fixed, weight), layer in zip(pieces, local, strict=True):
            value = transported_row(size, s, s**fixed, *layer)
            num = -(-value*SCALE // 1)
            nums.append(num)
            fixed_row[group] += weight*Q(num, SCALE)*(1-s if closed else 1)
        kernel.append(fixed_row)
        rest.append(Q(rem, SCALE))
        records.append(dict(remainder_upper_num=rem, cutoffs=[k for k, _ in local],
                            upper_num=nums))
    return kernel, rest, records


def extend_sign(sign, period_sites, alpha, unit, *, saved_lower=None, support=None,
                intervals=None, tube_shift=False, replay_sign=None):
    """Search a rational grid using an already checked, one-step comparison."""
    path = Path(sign["exit"])
    data = json.loads(path.read_bytes())
    record, = data["results"].values()
    if saved_lower is None:
        family, p, q, scale = checked_exit(path)
    else:
        # A bridge comparison can succeed even when the undiscounted
        # rows fail. We still need complete upper rows and the raw verdict.
        family, p, q = data["family"], Q(record["p"]), Q(record["q"])
        validate_exit_record(data, path, family, p, q, record, rows_only=True)
        scale = record["rate_scale"]
    cuts = row_cuts(family, record)
    if tube_shift:
        if support is None:
            raise ValueError("tube transport needs selector support")
        prepared = tube_cuts(p, record["rows"], cuts, support)
    savings = [Q(0)]*len(cuts) if saved_lower is None else list(map(Q, saved_lower))
    if len(savings) != len(cuts) or min(savings) < 0:
        raise ValueError("invalid overlap savings")
    height = (record["mask"]["top"]+1)*(1 if family == "H" else 2)
    other_scale = 3 if family == "H" else 1
    rho = Q(sign["rho_lower_per_B"])
    base = Q(sign["cover_occupation"])
    if (type(unit) is not int or unit <= 0 or alpha**other_scale != rho
            or sign["exit_family"] != family):
        raise ValueError("inconsistent sign sources")
    if "cover_secant" in sign:
        if not intervals:
            raise ValueError("missing base secant intervals")
        value, witness = best_secant(intervals, sign["cover_family"], 1-p, Q())
        product = Q(sign["exp_lower_rate"])*value**other_scale
        if (witness != sign["cover_secant"] or witness["lower_source"] != sign["cover"]
                or not 0 < value < 1 or product != Q(sign["exact_product"]) or product <= 1):
            raise ValueError("inconsistent base secant")
    elif base+p > 1:
        raise ValueError("inconsistent sign sources")
    b = cover_cut(period_sites, base, alpha)

    def attempt(k):
        s = p+Q(k, unit)
        if s >= 1:
            return None
        rows = []
        for (n, maximum, cutoff, portion), saved in (() if tube_shift else zip(cuts, savings, strict=True)):
            value = transported_row(n, s, maximum, cutoff, portion)
            # Only first-parent events are discounted. Their probabilities
            # and the two bridge discounts are nondecreasing in occupation.
            if support is None:
                value -= saved
            if value <= 0:
                raise ValueError("inconsistent overlap and row bounds")
            num = -(-value.numerator*SCALE // value.denominator)
            if support is None and num >= SCALE:
                return None
            rows.append(num)
        target = 1-s
        a = (alpha if target >= base else
             transported_cover(period_sites, base, alpha, target, b))
        secant = None
        if intervals:
            # Older witnesses passed over a probe exactly at the target.
            # Retain their original secant when checking those records.
            direct = support is not None and support.get("parents") is not None
            if replay_sign is not None:
                old = replay_sign["extension"].get("cover_secant")
                direct = bool(old and old["lower_source"] == old["upper_source"])
            a, secant = best_secant(intervals, sign["cover_family"], target, a, direct=direct)
        if not 0 < a < 1:
            return None
        if support is not None:
            if tube_shift:
                kernel, rest, parts = tube_image(s, support, prepared)
                evidence = separated_tilt(q, scale, a**other_scale, kernel, rest, support["caps"],
                                          step_p=s if support.get("next_steps") else None,
                                          parents=support.get("parents"),
                                          saved=None if replay_sign is None else
                                          replay_sign["extension"]["selector_witness"])
            else:
                evidence = shifted_witness(p, s, q, scale, a**other_scale, rows, support)
            if evidence is None:
                return None
            tilt = Q(evidence["tilt"])
        else:
            tilt = lifted_tilt(q, max(rows), height)
        product = tilt**scale * a**other_scale
        if product <= 1:
            return None
        proof = dict(exit_occupation=str(s), cover_occupation=str(target),
                     cutoffs=[row[2] for row in cuts], scale=SCALE, tilt=str(tilt),
                     period_sites=period_sites, cover_cut_sixteenths=b,
                     rho_lower_per_B=str(a**other_scale), exact_product=str(product))
        if support is None:
            proof["row_upper_num"] = rows
        elif tube_shift:
            proof.update(cutoffs=[item[2][0] for item in prepared], tube_transfer=parts,
                         selector_witness=evidence)
        else:
            proof.update(raw_row_upper_num=rows, selector_witness=evidence)
        if secant is not None:
            proof["cover_secant"] = secant
        return proof

    if replay_sign is not None:
        if "extension" not in replay_sign:
            return None
        k = (Q(replay_sign["extension"]["exit_occupation"])-p)*unit
        if k <= 0 or k.denominator != 1:
            raise ValueError("occupation grid mismatch")
        return attempt(int(k))
    best, lo, hi = None, 0, 1
    while (candidate := attempt(hi)) is not None:
        best, lo, hi = candidate, hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        candidate = attempt(mid)
        if candidate:
            best, lo = candidate, mid
        else:
            hi = mid
    return best
