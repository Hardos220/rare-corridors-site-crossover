"""Honeycomb contact prices with two additional exterior site bits.

Condition on the state of one more neighbour on each arm. The admissible
connections from the two first sites then give two monotone Boolean functions
of two bits. See reports/site_crossover_certificate.md, Section 6.6.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

from site_contact_profiles import _maximum, honeycomb_counts
from site_parent_relations import evaluate, forms, search


LAWS = tuple(product((0, 8, 10, 12, 14, 15), repeat=2))
GRID = 10**12


def costs(d, s, law):
    """Five resource coefficients and ten coefficients on interior moments."""
    first, second = law
    values = [Q() for _ in range(10)]
    resources = [Q() for _ in range(5)]
    for l, r, t, v in product(range(2), repeat=4):
        h = l+r+t+v
        p = s**h*(1-s)**(4-h)
        j = t+2*v
        a, b = l*(first >> j & 1), r*(second >> j & 1)
        hit = a | b
        # When the right exterior neighbour is itself a reached contact,
        # the new field at its parent can be forced closed in the suffix.
        restricted = hit if d == 2 else (l*first | r*second) >> t & 1
        resources[0] += p*hit
        resources[1] += p*a
        resources[2] += p*b
        resources[3] += p*a*(1-t)/(1-s)
        resources[4] += p*b*(1-v)/(1-s)
        if not hit:
            continue
        left, right = l*t*s**(2-d), Q(r if d == 1 else r*v)
        left2, right2 = l*t*s**2, right*s**(4-d)
        # z, L, R, zL, zR, zLR, zLL', zLL'R, zRR', zRR'L.
        values[0] += p
        values[3] -= p*left/2
        values[4] += p*(restricted*(1-right/2)-1)
        values[5] += p*left*(Q(1-restricted, 2)+restricted*right/3)
        values[6] -= p*left2/6
        values[7] += p*left2*(1-restricted*(1-right))/6
        values[8] -= p*right2*restricted/6
        values[9] += p*right2*restricted*left/6
    return tuple(resources), values


@lru_cache(maxsize=16)
def inequalities(d, s):
    """Each bound must hold for every wiring of the interior and every law."""
    if d not in (1, 2) or not isinstance(s, Q) or not 0 < s < 1:
        raise ValueError("invalid contact law")
    a, b = s.numerator, s.denominator-s.numerator
    powers = [a**k*b**(9-k) for k in range(10)]
    masses = [tuple(sum(n*w for n, w in zip(c, powers, strict=True)) for c in profile)
              for profile in honeycomb_counts(d)]
    left, right = d*s**3/10, s**3/5
    rows = [((Q(1), Q(), Q(), Q(), Q()),
             _maximum(masses, (0, left, right, 0, 0, 0, 0, 0, 0, 0)))]
    for law in LAWS[1:]:
        coefficients, values = costs(d, s, law)
        values[1], values[2] = coefficients[0]*left, coefficients[0]*right
        rows.append((coefficients, _maximum(masses, values)))
    return tuple(rows)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def check_prices(rows, prices):
    if len(prices) != 5 or min(prices) < 0 or any(dot(a, prices) < b for a, b in rows):
        raise ValueError("insufficient exterior prices")


def propose(rows, objective):
    """Use a floating point LP to choose the four nonconstant coefficients."""
    import warnings
    from scipy.optimize import linprog, OptimizeWarning
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*threads.*")
        opt = linprog(list(map(float, objective)), [[-float(v) for v in a] for a, _ in rows],
                      [-float(b) for _, b in rows], method="highs", options={"threads": 1})
    if not opt.success:
        raise ValueError("no exterior price proposal")
    other = tuple(Q(max(0, round(float(v)*GRID)), GRID) for v in opt.x[1:])
    base = max((b-dot(a[1:], other))/a[0] for a, b in rows)
    prices = (Q(-(-base*GRID//1), GRID), *other)
    check_prices(rows, prices)
    return prices


def improved_terms(kernel, parents, ratio, tilt, s, *, saved=None, guess=(1, 1, 1, 1)):
    """Add one feasible alternative per profile to the original comparison."""
    table, terms = {}, []
    for row, law in zip(kernel, parents, strict=True):
        term = forms(row, law, ratio, tilt, s)
        pieces = term[0]
        groups = tuple(row)
        for k, _, _, d, side in law.five:
            j, h, rule, _, _ = groups[k]
            first = rule[2][::1-2*side]
            rates = [(idx, s**n*tilt**dh*weight) for n, steps in enumerate((first, law.branches[k]), 1)
                     for idx, dh, weight in steps]
            # Geometry determines the four successors; the proposal can be
            # reused for every occurrence of this profile and central type.
            key = f"{d}:{j}"
            if key not in table:
                rows = inequalities(d, s)
                if saved is None:
                    objective = (1, *(v*guess[idx]/guess[j] for idx, v in rates))
                    vector = propose(rows, objective)
                else:
                    vector = tuple(map(Q, saved[key]))
                    check_prices(rows, vector)
                table[key] = vector
            a, *slopes = table[key]
            option = ((j, ratio**h*a), *((idx, ratio**h*v*c)
                      for (idx, v), c in zip(rates, slopes, strict=True)))
            # Other singleton terms can be credits from adjacent profiles.
            loc, = [pos for pos, choices in enumerate(pieces[k]) if len(choices) > 1]
            pieces[k][loc] += (option,)
        terms.append(term)
    rendered = {key: list(map(str, values)) for key, values in table.items()}
    if saved is not None and saved != rendered:
        raise ValueError("unexpected exterior price table")
    return terms, rendered


def gate_witness(q, kernel, rest, ratio, s, parents, saved=None):
    """The LP is a proposal only. Replay uses rational multipliers and prices."""
    tilt = q*ratio
    if tilt <= 1:
        raise ValueError("invalid tilt")
    terms, table = improved_terms(kernel, parents, ratio, tilt, s,
                                  saved=None if saved is None else saved["gate_prices"])
    if saved is None:
        proposal = search(terms, parents, rest, s)
        if proposal is None:
            return None
        x, duals = proposal
    else:
        x, duals = saved["multiplier"], saved["parent_dual"]
    rows = evaluate(terms, parents, rest, s, x, duals)
    if any(a >= b for a, b in zip(rows, x, strict=True)):
        if saved is not None:
            raise ValueError("gate comparison failed")
        return None
    return dict(tilt=str(tilt), ratio=str(ratio), multiplier=x, parent_dual=duals, gate_prices=table,
                row_upper=[str(a/b) for a, b in zip(rows, x, strict=True)])
