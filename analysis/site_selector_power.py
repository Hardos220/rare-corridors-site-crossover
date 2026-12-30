"""Lower the occupation in a plane exit test before combining the two rates.

The growing part of each selector has probability m at p, with l <= m <= u.
At s <= p**e its probability is at most m**e. Use an upper chord on [l,u]
and charge the unknown part m-l at that chord's slope. For a second parent
on T the closed site is outside the growing event; change its factor exactly.
"""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from site_crossover_certificate import reciprocal_log_bound
from site_exit_tubes import selector_bounds
from site_occupation_shift import row_cuts, separated_tilt, tube_cuts, tube_image
from site_parent_relations import parent_witness
from site_rate_balance import power_floor, rate_power
from site_strip_certify import SCALE


GRID = 1 << 96


def chord(lo, hi, exponent):
    """A + B*(m-lo) >= m**exponent; return integer A and B on GRID."""
    if not 0 <= lo <= hi <= 1 or not 1 <= exponent <= 2:
        raise ValueError("invalid selector chord")

    def above(x):
        return -(-GRID // power_floor(1/x, exponent)) if x else 0

    a = above(lo)
    b = max(0, -((a-above(hi)) // (hi-lo))) if hi > lo else 0
    return a, b


def shifted_kernel(family, record, tubes, s, exponent, *, reach_caps=None, entropy=False):
    p = Q(record["p"])
    if not 0 < s < p < 1 or exponent < 1 or power_floor(p, exponent) < s:
        raise ValueError("invalid downward selector exponent")
    upper = [Q(row["weight_upper_num"], SCALE) for row in record["rows"]]
    links, support = {}, {}
    _, rest = selector_bounds(
        family, record, tubes, upper, bridges=links, support=support,
        chains=True, next_steps=True, parent_relations=True, local_paths=True,
        joint_contacts=True, contact_profiles=True, branch_caps=True, contact_p=s)
    rows, parents, chords = [], [], []
    if reach_caps is not None and (family != "H" or len(reach_caps) != len(rest)):
        raise ValueError("wrong H endpoint bounds")
    if entropy:
        import site_hex_entropy as hexes
        if family != "H":
            raise ValueError("hexagon transport requires H")
        extra = hexes.increment(record, s, exponent)
    for pieces, row, rem in zip(support["pieces"], support["parents"], rest, strict=True):
        masses, slopes, prices = {}, [], []
        for piece, base in zip(pieces, row.base, strict=True):
            group, num, closed, _, _, weight = piece
            old, new = ((1-p, 1-s) if closed else (Q(1), Q(1)))
            lo = Q(num, SCALE)
            # Even an event with a prescribed closure requires the open root.
            hi = min(p, lo+rem/(old*base))
            if reach_caps is not None:
                hi = min(hi, Q(reach_caps[len(rows)][len(prices)], GRID))
            if entropy and extra and hi <= p**hexes.LOSS:
                a, b = hexes.chord(lo, hi, p, exponent, extra)
            else:
                a, b = chord(lo, hi, exponent)
            prices.append([a, b])
            masses[group] = weight*new*Q(a, GRID)
            slopes.append(new/old*Q(b, GRID))
        rows.append(masses)
        parents.append(row._replace(residual_slopes=tuple(slopes)))
        chords.append(prices)
    witness = dict(exit_occupation=str(s), exponent=str(exponent), grid=GRID,
                   bridges=links["bridges"], chords=chords)
    if reach_caps is not None:
        witness["reach_caps"] = reach_caps
    if entropy:
        rule = hexes.RULE if s >= Q(149, 250) else hexes.WIDE
        witness["entropy"] = dict(rule=rule, increment=str(extra))
    return rows, rest, parents, witness


def _above(q, scale, lower):
    """First ratio on the millionth grid giving a strict rate improvement."""
    a, b = 0, 2_000_000
    while b-a > 1:
        mid = (a+b)//2
        if (q*Q(mid, 10**6))**scale > lower:
            b = mid
        else:
            a = mid
    return b


def improve(coefficient, sources, supports, unit, *, replay=None):
    """Try several complementary probes. Replay needs only the successful one."""
    if replay is not None and "power_upper" not in replay:
        return
    pair = coefficient["upper_sources"]
    weak, strong = sorted(("H", "T"), key=lambda f: Q(pair["exp_rate_"+f]))
    p, r = (Q(pair["occupation_"+f]) for f in (weak, strong))
    path = Path(pair[strong])
    if p+r < 1 or path not in supports or Path(pair[weak]) not in supports:
        raise ValueError("selector powers require two complementary bridge sources")
    info = sources[pair[weak]]["proof"]
    raw = Path(info["tubes"]).read_bytes()
    if sha256(raw).hexdigest() != info["tubes_sha256"]:
        raise ValueError("selector source changed")
    tubes = json.loads(raw)
    first, second = (next(iter(json.loads(Path(pair[f]).read_bytes())["results"].values()))
                     for f in (weak, strong))
    q, scale = Q(first["q"]), first["rate_scale"]
    support = supports[path]
    prep = tube_cuts(r, second["rows"], row_cuts(strong, second), support)
    old = coefficient.get("balance_upper")
    best = Q(old["exp_rate"] if old else pair["exp_rate_"+weak])
    result = None
    saved = None if replay is None else replay["power_upper"]

    def attempt(k, lower):
        u = r+Q(k, unit)
        s = 1-u
        if k <= 0 or not 0 < s < p or u >= (Q(1, 2) if strong == "T" else Q(5, 8)):
            raise ValueError("invalid complementary selector occupations")
        _, exponent = rate_power(p, s, Q(2))
        kernel, rest, parents, rec = shifted_kernel(weak, first, tubes, s, exponent)
        moved, remainder, parts = tube_image(u, support, prep)

        def test(m):
            ratio = Q(m, 10**6)
            rate = (q*ratio)**scale
            if not 0 < ratio <= 2 or rate <= lower:
                return None
            a = parent_witness(q, kernel, rest, ratio, s, parents,
                               None if saved is None else saved["down"]["selector_witness"])
            if a is None:
                return None
            b = separated_tilt(Q(second["q"]), second["rate_scale"], 1/rate, moved,
                               remainder, support["caps"], step_p=u, parents=support["parents"],
                               saved=None if saved is None else saved["up"]["selector_witness"])
            if b is None:
                return None
            return rate, dict(family=weak, exp_rate=str(rate),
                              down=dict(rec, selector_witness=a),
                              up=dict(exit_occupation=str(u), tube_transfer=parts,
                                      cutoffs=[c[2][0] for c in prep], selector_witness=b))

        if saved is not None:
            ratio = Q(saved["down"]["selector_witness"]["ratio"])*10**6
            if ratio.denominator != 1:
                raise ValueError("selector tilt outside grid")
            return test(int(ratio))
        low = _above(q, scale, lower)
        proposal = test(low)
        if proposal is None:
            return None
        step = 256
        while (candidate := test(low+step)) is not None:
            proposal, low, step = candidate, low+step, step*2
        high = low+step
        while high-low > 1:
            mid = (low+high)//2
            if (candidate := test(mid)) is None:
                high = mid
            else:
                proposal, low = candidate, mid
        return proposal

    if saved is not None:
        k = (Q(saved["up"]["exit_occupation"])-r)*unit
        if k.denominator != 1:
            raise ValueError("selector occupation outside grid")
        proposal = attempt(int(k), best)
        if proposal is None or proposal[1] != saved:
            raise ValueError("selector power witness mismatch")
        best, result = proposal
    elif old:
        limit = int((Q(old["exit_occupation"])-r)*unit)
        for k in dict.fromkeys([max(1, limit*n//100) for n in (85, 93, 97)]):
            if (proposal := attempt(k, best)) is not None:
                best, result = proposal
    if result is not None:
        if best > max(Q(coefficient["lower_sources"]["exp_rate_"+f]) for f in ("H", "T")):
            raise ValueError("inconsistent complementary bounds")
        coefficient.update(upper=reciprocal_log_bound(best, lower=False),
                           upper_exact=f"1/log({best})", power_upper=result)
