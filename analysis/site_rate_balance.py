"""Complementary occupation witnesses for bounds on the common plane rate.

For a product-measure increasing event A and t >= 1, P_(p**t)(A) <= P_p(A)**t.
See Section 6.1 of reports/site_crossover_certificate.md. Searches here only
choose rational witnesses; their optimality is not needed.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

from site_crossover_certificate import reciprocal_log_bound
from site_occupation_shift import (best_secant, cover_cut, down, powers, row_cuts,
                                   separated_tilt, transported_cover, tube_cuts, tube_image)


def power_floor(x, exponent):
    """A lower bound on x**exponent for exponents on the secant grid."""
    bits = exponent * (1 << 22)
    if bits.denominator != 1 or not 0 <= bits < 64 << 22:
        raise ValueError("exponent outside the dyadic grid")
    result = Q(1)
    for i, term in enumerate(powers(x)):
        if int(bits) & (1 << (27-i)):
            result = down(result * term)
    return result


def rate_power(p, target, factor):
    """Improve a rate lower bound at smaller p, or a survival lower bound at larger p.

    If target < p the factor is exp(L) > 1. If target > p it is exp(-U) < 1.
    Each comparison is in the units of the supplied bound.
    """
    if not (0 < p < 1 and 0 < target < 1 and factor > 0
            and ((target < p and factor > 1) or (target > p and factor < 1))):
        raise ValueError("wrong direction for rate comparison")
    unit = 1 << 22
    if target < p:
        # Certify p**t >= target. The unchanged exponent 1 is always valid.
        lo, hi = unit, 2*unit
        while hi-lo > 1:
            mid = (lo+hi)//2
            if power_floor(p, Q(mid, unit)) >= target:
                lo = mid
            else:
                hi = mid
        t = Q(lo, unit)
    else:
        # Certify p**t <= target by bounding the reciprocal from below.
        lo, hi = 0, unit
        while hi-lo > 1:
            mid = (lo+hi)//2
            if power_floor(1/p, Q(mid, unit)) >= 1/target:
                hi = mid
            else:
                lo = mid
        t = Q(hi, unit)
    value = power_floor(factor, t)
    return (value, t) if value > factor else (factor, Q(1))


def survival_at(family, target, intervals, cutoffs):
    """Return a lower factor per B, recording the source of the best bound."""
    best, witness = Q(0), None
    for path, (f, _, p, m, alpha, _) in intervals.items():
        if f != family:
            continue
        source = dict(source=path.as_posix())
        if target < p:
            b = cutoffs[path]
            value = transported_cover(m, p, alpha, target, b)
            source.update(cut_sixteenths=b)
        elif target > p:
            value, t = rate_power(p, target, alpha)
            source.update(power=str(t))
        else:
            value = alpha
        if value > best:
            best, witness = value, source
    best, secant = best_secant(intervals, family, target, best)
    if secant:
        witness = dict(secant=secant)
    if witness is None or not 0 < best < 1:
        raise ValueError("no positive survival factor")
    witness.update(occupation=str(target), primitive=str(best))
    return best**(3 if family == "T" else 1), witness


def balance_covers(intervals, unit, initial):
    """Improve the lower bound on a* using two upper rates at complementary sites."""
    cuts = {path: cover_cut(m, p, a) for path, (_, _, p, m, a, _) in intervals.items()}
    best, proof = initial, None
    lo, hi = unit//2+1, 5*unit//8
    while lo <= hi:
        j = (lo+hi)//2
        p = Q(j, unit)
        h, H = survival_at("H", p, intervals, cuts)
        t, T = survival_at("T", 1-p, intervals, cuts)
        if min(h, t) > best:
            best, proof = min(h, t), dict(H=H, T=T)
        if h < t:
            lo = j+1
        else:
            hi = j-1
    return 1/best, proof


def balance_exits(pair, supports, unit, replay=None):
    """Move the limiting lower-rate probe down and transport its partner up."""
    weak, strong = sorted(("H", "T"), key=lambda f: Q(pair["exp_rate_"+f]))
    base = Q(pair["exp_rate_"+weak])
    p, r = (Q(pair["occupation_"+f]) for f in (weak, strong))
    path = Path(pair[strong])
    if p+r < 1 or path not in supports:
        return base, None
    record, = json.loads(path.read_bytes())["results"].values()
    support = supports[path]
    prep = tube_cuts(r, record["rows"], row_cuts(strong, record), support)
    q, scale = Q(record["q"]), record["rate_scale"]

    def attempt(k):
        s = r+Q(k, unit)
        if s >= (Q(1, 2) if strong == "T" else Q(5, 8)):
            return None
        lower, t = rate_power(p, 1-s, base)
        kernel, rest, parts = tube_image(s, support, prep)
        test = separated_tilt(q, scale, 1/lower, kernel, rest, support["caps"],
                              step_p=s if support.get("next_steps") else None,
                              parents=support.get("parents"),
                              saved=None if replay is None else replay["balance_upper"]["selector_witness"])
        if test is None:
            return None
        return lower, dict(power_family=weak, exponent=str(t), exp_rate=str(lower),
                           exit_occupation=str(s), cutoffs=[c[2][0] for c in prep],
                           selector_witness=test, tube_transfer=parts)

    if replay is not None:
        if "balance_upper" not in replay:
            return base, None
        k = (Q(replay["balance_upper"]["exit_occupation"])-r)*unit
        if k <= 0 or k.denominator != 1:
            raise ValueError("balance occupation grid mismatch")
        proposal = attempt(int(k))
        if proposal is None or proposal[0] <= base:
            raise ValueError("balance witness mismatch")
        return proposal
    best, lo, hi = (base, None), 0, 1
    while (proposal := attempt(hi)) is not None:
        best, lo, hi = proposal, hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if (proposal := attempt(mid)) is not None:
            best, lo = proposal, mid
        else:
            hi = mid
    return best if best[0] > base else (base, None)


def balance(coefficient, intervals, supports, unit, replay=None):
    """Keep the original complementary probes and attach strict improvements."""
    if not coefficient["lower"] or not coefficient["upper"]:
        raise ValueError("balancing needs both complementary comparisons")
    pair = coefficient["lower_sources"]
    start = 1/max(Q(pair["exp_rate_"+f]) for f in ("H", "T"))
    upper, covers = balance_covers(intervals, unit, start)
    lower, exits = balance_exits(coefficient["upper_sources"], supports, unit, replay)
    if not 1 < lower <= upper:
        raise ValueError("contradictory balanced bounds")
    if covers:
        coefficient.update(lower=reciprocal_log_bound(upper, lower=True),
                           lower_exact=f"1/log({upper})", balance_lower=covers)
    if exits:
        coefficient.update(upper=reciprocal_log_bound(lower, lower=False),
                           upper_exact=f"1/log({lower})", balance_upper=exits)
