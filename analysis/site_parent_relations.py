"""Exact row bounds using reach probabilities of neighbouring exit parents.

Sections 3.11–3.15 of reports/site_crossover_certificate.md give the inequalities.
Only the search uses a floating-point LP. A saved witness is checked without
the solver, by evaluating a nonnegative combination of the inequalities.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from typing import NamedTuple
import warnings

from site_exit_bridges import continuation_cost


class ParentRow(NamedTuple):
    base: tuple        # q**height times the original weight ratio
    shared: dict       # eligible first selector -> corresponding second selector
    relations: tuple   # incidence and kind, independent of the occupation
    joint: tuple = ()  # source, path length, reserved gain, signed marginal probabilities
    overflow: tuple = ()
    five: tuple = ()
    fans: tuple = ()
    branches: dict | None = None
    residual_slopes: tuple = ()  # per-selector transport, in original mass units

    def slopes(self):
        if not self.residual_slopes:
            return (1,)*len(self.base)
        if len(self.residual_slopes) != len(self.base) or min(self.residual_slopes) < 0:
            raise ValueError("invalid selector transport slopes")
        return self.residual_slopes


class Switch(NamedTuple):
    ceilings: tuple  # take the largest certified linear allowance
    shift: list
    extra: tuple | None = None  # a verified branch multiplier also available to this fan

    def limit(self, x, amounts):
        bound = max(sum(a*x[j] for j, a in form) for form in self.ceilings)
        return int(bound) + amounts.get(self.extra, 0)


@lru_cache(maxsize=3)
def joint_profiles(d):
    """Conditional counts after fixing every bit outside a short open path.

    Extra edges encode all possible connections through the fixed complement.
    The source may touch any subset of the path, including a single endpoint.
    """
    if d not in (1, 2, 3):
        raise ValueError("invalid simultaneous reach distance")
    n = d+1
    optional = [(i, j) for i, j in combinations(range(n), 2) if j > i+1]
    profiles = set()
    for extra in range(1 << len(optional)):
        edges = [3 << i for i in range(d)]
        edges.extend((1 << i) | (1 << j) for k, (i, j) in enumerate(optional) if extra >> k & 1)
        for source in range(1, 1 << n):
            both = [0]*(n+1)
            count = [0]*(n+1)
            for mask in range(1 << n):
                reached = mask & source
                while True:
                    old = reached
                    for e in edges:
                        if reached & e:
                            reached |= mask & e
                    if reached == old:
                        break
                hits = (reached & 1)+(reached >> d)
                count[mask.bit_count()] += hits
                both[mask.bit_count()] += hits == 2
            profiles.add((tuple(both), tuple(count)))
    return tuple(sorted(profiles))


@lru_cache(maxsize=512)
def joint_factor(d, s):
    """Lower bound on P(both) / (P(left) + P(right)) in every wiring."""
    a, b = s.numerator, s.denominator-s.numerator
    powers = [a**k*b**(d+1-k) for k in range(d+2)]

    def mass(coeffs):
        return sum(x*y for x, y in zip(coeffs, powers, strict=True))

    return min(Q(mass(both), mass(count)) for both, count in joint_profiles(d))


def parent_row(entries, plan, rules, index, weights, i, q, *, branch_nbr=None):
    """Index parent events in exactly the order used by the tube certificate."""
    base, first, second, relations = [], {}, {}, set()
    for k, (z, u, closed, target) in enumerate(entries):
        base.append(q**z[2]*weights[index[target]]/weights[i])
        if closed is None:
            a = first.setdefault(u, k)
            if a != k:
                relations.update([("reach", a, k, 0), ("reach", k, a, 0)])
        else:
            second[z] = k
    for path, _ in plan["paths"]:
        a, b = first[tuple(path[0])], first[tuple(path[-1])]
        if a != b:
            d = len(path)-1
            relations.update([("reach", a, b, d), ("reach", b, a, d)])
    for k in second.values():
        _, v, u, _ = entries[k]
        a = first[u]
        # Opening u in place of its required closure reaches u via v.
        relations.add(("open", a, k, 0))
        if v in first:
            b = first[v]
            relations.update([("reach", a, b, 1), ("reach", b, a, 1),
                              ("closed", b, k, 0), ("lower", a, b, k), ("upper", a, b, k)])
    shared = {}
    routes = {tuple(z): tuple(path[0]) for z, path in plan.get("detours", ())}
    for k, (z, u, closed, _) in enumerate(entries):
        if closed is None and z in routes and z in rules:
            b = second[routes[z]]
            if entries[b][1] != u or entries[b][2] is None:
                raise ValueError("detour does not share its second parent")
            shared[k] = b
    joint, overflow, fans = [], [], []
    by_site = {z: k for k, (z, _, c, _) in enumerate(entries) if c is None}
    five = tuple((by_site[tuple(z)], by_site[tuple(left)], by_site[tuple(right)], d, side)
                 for z, left, right, d, side in plan.get("five", ()))
    if "joint" in plan:
        lengths = {(tuple(b[0]), tuple(b[-1])): len(a)-1 for a, b in plan["paths"]}
        for z, w, credit in plan["joint"]:
            z, w = tuple(z), tuple(w)
            a, b = by_site[z], by_site[w]
            joint.append((a, lengths[z, w], Q(credit), ((a, 1), (b, 1))))
    if "overflow" in plan:
        fan_sites = set(map(tuple, plan.get("fans", ())))
        for z, limit in plan["overflow"]:
            z = tuple(z)
            overflow.append((by_site[z], limit))
            if z in second:
                overflow.append((second[z], limit))
        for z, path in plan["alternate"]:
            z = tuple(z)
            if z not in routes:
                continue
            w = routes[z]
            # With u closed, the upper reach probability is M(x)-M(u)+e_w.
            # Use both endpoints of the path avoiding u.
            a, b = by_site[z], by_site[w]
            if (shared.get(a) != second[w] or entries[second[z]][1] != tuple(path[0])
                    or entries[b][1] != tuple(path[-1])):
                raise ValueError("inconsistent closed-parent path")
            k = second[z]
            joint.append((k, len(path)-1, None, ((k, 1), (b, 1), (a, -1), (second[w], 1))))
            if z in fan_sites:
                fans.append((k, first[tuple(path[0])], b))
        if len(fans) != len(fan_sites):
            raise ValueError("incomplete triangular fan")
    branches = None
    if branch_nbr is not None:
        from site_contact_profiles import branch_geometry
        branches = branch_geometry(branch_nbr, entries, plan, index, weights, five, fans)
    return ParentRow(tuple(base), shared, tuple(sorted(relations)), tuple(joint), tuple(overflow),
                     five, tuple(fans), branches)


def inequality(key, s):
    """Sparse coefficients on *unweighted* probabilities, dot product >= 0."""
    kind, a, b, k = key
    if kind == "reach":
        return ((b, 1), (a, -s**k))
    if kind == "open":
        return ((a, 1-s), (b, -s))
    if kind == "closed":
        return ((a, 1-s), (b, -1))
    if kind == "lower":
        return ((b, 1), (a, -s), (k, -1))
    if kind == "upper":
        return ((a, s), (b, -1), (k, 1+s))
    raise ValueError("invalid parent relation")


def gate_savings(cap, args, s):
    """Mix the H rebates with the certified bound on two available branches."""
    single, degree, inner, both_single = args
    if not 0 <= degree <= 2 or not 0 <= 1-cap <= min(inner, single) <= max(inner, single) <= both_single <= 1:
        raise ValueError("invalid gate bounds")
    g = 1-(1-s)**degree
    bound = (2-s)*g/(1+(1-s)*g)
    return (bound*(1-cap)+(1-bound)*inner,
            bound*single+(1-bound)*both_single)


def branch_ceilings(j, steps, s, tilt):
    """Extra T gain in units of s, before splitting it between the joint bounds."""
    scale = (1-s)/s
    # Zero retains the Harris bound. Each remaining alternative pays
    # for w closed and the union of the two possible last neighbours.
    choices = [()]
    for side in (-1, 0, 1):
        form = [(j, scale)]
        for i, ((k, dh, weight), (l, delta, far)) in enumerate(steps):
            cost = scale*s*tilt**dh*weight
            form.append((k, -cost*(1-s*s if i == side else 1)))
            if i == side:
                form.append((l, -scale*s**4*tilt**delta*far))
        choices.append(tuple(form))
    return tuple(choices)


def forms(row, parents, ratio, tilt, s):
    """Linear costs on x. Each term is the minimum of its alternative forms.

    For T, put the extra cost of a failed detour on the selector that
    requires the upper parent to be closed. Its original weight can differ.
    """
    pieces = [[] for _ in row]
    known = []
    groups = tuple(row)
    reserve = {}
    switches = {}
    fans = {k: (v, x) for k, v, x in parents.fans}
    five = {k: (left, right, d, side) for k, left, right, d, side in parents.five}
    for k, depth in parents.overflow:
        j, h = groups[k][:2]
        pieces[k].append((((j, ratio**h*s**depth),),))
    for k, length, credit, signed in parents.joint:
        j, h, _, cap, _ = groups[k]
        if credit is None:
            # Replace the one-sided alternate-path rebate on T.
            credit = s
            pieces[k].append((((j, ratio**h*(1-cap)),),))
        else:
            reserve[k] = reserve.get(k, 0)+credit
        rate = ratio**h*credit*parents.base[k]
        alpha = joint_factor(length, s)
        gain = rate*alpha
        for other, sign in signed:
            pieces[other].append((((j, -sign*gain/parents.base[other]),),))
        if k in fans:
            from site_contact_profiles import fan_slacks
            fan_slacks()
            v, x = fans[k]
            if length != 3 or signed[1] != (x, 1) or signed[2][1] != -1:
                raise ValueError("wrong triangular fan endpoints")
            u = signed[2][0]
            # Replace an arbitrary fraction of the old joint bound by the
            # fan bound. The same fraction must be used on every marginal.
            shift = [(other, (gain-rate)*sign) for other, sign in signed]
            shift.extend((other, rate*(1-s)*c) for other, c in ((v, 1), (x, 1), (u, -s)))
            extra = None
            if parents.branches is not None:
                extra = ("branch", k, v, x)
                switches[extra] = Switch(branch_ceilings(j, parents.branches[k], s, tilt),
                                         [(other, -sign*gain) for other, sign in signed])
            switches["fan", k, v, x] = Switch((((j, 1),),), shift, extra)
    for k, ((j, h, rule, cap, position), mass) in enumerate(row.items()):
        if position != k or not 0 < cap <= 1 or mass < 0:
            raise ValueError("invalid parent-selector order or mass")
        known.append(mass/cap)
        t = ratio**h
        if k in five:
            from site_contact_profiles import branch_forms, honeycomb_forms
            left, right, d, side = five[k]
            if k in reserve or rule is None or rule[0] != "H":
                raise ValueError("incompatible five-contact rule")
            children = rule[2][::1-2*side]
            further = None if parents.branches is None else parents.branches[k]
            a, b, options = honeycomb_forms(d, s) if further is None else branch_forms(d, s)
            for other, credit in ((left, a), (right, b)):
                pieces[other].append((((j, -t*parents.base[k]*credit/parents.base[other]),),))
            rates = [(idx, t*s*tilt**dh*weight) for idx, dh, weight in children]
            if further is not None:
                rates.extend((idx, t*s**2*tilt**dh*weight) for idx, dh, weight in further)
            pieces[k].append(tuple(
                ((j, t*base), *((idx, rate*slope) for (idx, rate), slope in zip(rates, slopes, strict=True)
                                if slope)) for base, *slopes in options))
            continue
        available = reserve.get(k, 0)
        if available > cap:
            raise ValueError("excessive simultaneous reach credit")
        direct = ((j, t*cap),)
        if rule is None:
            pieces[k].append((direct,))
            continue
        family, args, children = rule
        v, w = (part[0] for part in rule[2])
        if family == "H" and len(args) == 4:
            delta, single = gate_savings(cap, args, s)
            slope = (single-delta)*(2-s)/s
            choices = [((j, t*(1-delta)),)]
            if 0 < slope <= 1-single-available:
                choices.append(((j, t*(1-single-slope)), *(
                    (idx, t*slope*s*tilt**dh*weight) for idx, dh, weight in children)))
            pieces[k].append(tuple(choices))
            continue
        a, b, c = continuation_cost(rule, s, tilt)
        if family == "H":
            choices = (direct, ((j, t*a), (v, t*b), (w, t*c))) if a >= available else (direct,)
            pieces[k].append(choices)
        else:
            other = parents.shared[k]
            pieces[k].append((((j, t*(1-s)),),))
            # continuation_cost averaged this additional charge using the
            # upper probability 1-s. Here we know the actual event index.
            r = t*parents.base[k]/parents.base[other]
            choices = [((j, r*(s-s**3)),), ((v, r*b/(1-s)), (w, r*c/(1-s)))]
            if args:
                # Each successful continuation via one of the last two
                # neighbours can also reach the other, except for a path
                # through its far neighbour. See Section 3.12.
                coeff = r*s*(1-s)
                first, last = (s*tilt**dh*weight for _, dh, weight in children)
                for side, (idx, dh, weight) in enumerate(args):
                    far = s**2*tilt**dh*weight
                    choices.append(((v, coeff*first*(1-s**2 if side == 0 else 1)),
                                    (w, coeff*last*(1+s-(s**2 if side == 1 else 0))),
                                    (idx, coeff*s**2*far)))
            pieces[other].append(tuple(choices))
    if len(known) != len(parents.base):
        raise ValueError("incomplete selector support")
    return pieces, known, switches


def selector_prices(terms, row, s, x, dual):
    """Combine all signed prices before clipping them at zero."""
    pieces, _, switches = terms
    prices = [sum(min(sum(a*x[j] for j, a in form) for form in term)
                  for term in selector) for selector in pieces]
    unused = set(row.relations) | switches.keys()
    amounts = {tuple(item[:-1]): item[-1] for item in dual if len(item) == 5}
    for item in dual:
        key, value = tuple(item[:-1]), item[-1]
        if (len(item) != 5 or any(type(v) is not int for v in item[1:])
                or key not in unused or value <= 0):
            raise ValueError("invalid or repeated parent relation")
        unused.remove(key)
        if key in switches:
            rule = switches[key]
            if value > rule.limit(x, amounts):
                raise ValueError(f"excessive {key[0]} multiplier")
            coeffs = rule.shift
        else:
            coeffs = inequality(key, s)
        for k, coefficient in coeffs:
            prices[k] += value*coefficient/row.base[k]
    return [max(Q(), v) for v in prices]


def evaluate(terms, parents, rest, s, x, multipliers):
    """Verify and apply one rational dual witness, including all zero tubes."""
    if (len(x) != len(terms) or len(x) != len(multipliers)
            or any(type(v) is not int or v <= 0 for v in x) or not 0 < s < 1):
        raise ValueError("invalid parent multipliers")
    rows = []
    for term, row, residual, dual in zip(terms, parents, rest, multipliers, strict=True):
        _, known, _ = term
        prices = selector_prices(term, row, s, x, dual)
        if residual < 0:
            raise ValueError("negative row residual")
        peak = max(a*b for a, b in zip(row.slopes(), prices, strict=True))
        rows.append(sum(a*b for a, b in zip(known, prices, strict=True))+residual*peak)
    return rows


def search(terms, parents, rest, s):
    """Propose positive x and dual coefficients; LP tolerances prove nothing."""
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import coo_matrix

    n = len(terms)
    # Variables: x, common slack, then per row a residual price, one
    # nonnegative price per selector, and nonnegative dual coefficients.
    objective = [0.]*n+[-1.]
    bounds = [(0.01, None)]*n+[(None, None)]
    entries, rhs, offsets = [], [], []
    for i, ((pieces, known, switches), row, residual) in enumerate(zip(terms, parents, rest, strict=True)):
        peak = len(objective)
        start = peak+1
        dual = start+len(known)
        offsets.append(dual)
        size = 1+len(known)+len(row.relations)+len(switches)
        objective.extend([0.]*size)
        bounds.extend([(0, None)]*size)
        r = len(rhs)
        entries.extend([(r, peak, float(residual)), (r, i, -1.), (r, n, 1.)])
        rhs.extend([0.]*(1+2*len(known)))
        slopes = row.slopes()
        for k, selector in enumerate(pieces):
            a = r+1+2*k
            entries.extend([(r, start+k, float(known[k])), (a, start+k, -1.),
                            (a+1, start+k, float(slopes[k])), (a+1, peak, -1.)])
            for term in selector:
                # Either form is an upper bound. Use the cheaper one at
                # x=1 for this search; evaluate() takes the actual minimum.
                chosen = min(term, key=lambda form: sum(v for _, v in form))
                entries.extend((a, j, float(v)) for j, v in chosen)
        for l, key in enumerate(row.relations):
            for k, coeff in inequality(key, s):
                entries.append((r+1+2*k, dual+l, float(coeff/row.base[k])))
        columns = {key: dual+l for l, key in enumerate(switches, start=len(row.relations))}
        for key, rule in switches.items():
            chosen = max(rule.ceilings, key=lambda form: sum(v for _, v in form))
            entries.append((len(rhs), columns[key], 1.))
            entries.extend((len(rhs), j, -float(c)) for j, c in chosen)
            if rule.extra is not None:
                entries.append((len(rhs), columns[rule.extra], -1.))
            rhs.append(0.)
            for k, coeff in rule.shift:
                entries.append((r+1+2*k, columns[key], float(coeff/row.base[k])))
    ii, jj, values = zip(*entries, strict=True)
    A = coo_matrix((values, (ii, jj)), shape=(len(rhs), len(bounds))).tocsr()
    norm = np.zeros((1, len(bounds)))
    norm[0, :n] = 1.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*threads.*")
        solution = linprog(objective, A_ub=A, b_ub=rhs, A_eq=norm, b_eq=[n], bounds=bounds,
                           method="highs", options={"threads": 1})
    if not solution.success:
        return None
    vals = [round(v*10**10) for v in solution.x.tolist()]
    duals = [[[*key, vals[offset+k]] for k, key in enumerate(row.relations)
               if vals[offset+k] > 0] for offset, row in zip(offsets, parents, strict=True)]
    for offset, row, dual, (_, _, switches) in zip(offsets, parents, duals, terms, strict=True):
        amounts = {}
        for k, (key, rule) in enumerate(switches.items(), start=len(row.relations)):
            amount = min(rule.limit(vals, amounts), vals[offset+k])
            if amount > 0:
                amounts[key] = amount
                dual.append([*key, amount])
    return vals[:n], duals


def parent_witness(q, kernel, rest, ratio, s, parents, saved=None):
    """Check a candidate at one tilt. During replay no optimization is used."""
    if q*ratio <= 1 or ratio <= 0 or not 0 < s < 1:
        return None
    terms = [forms(row, data, ratio, q*ratio, s) for row, data in zip(kernel, parents, strict=True)]
    if saved is None:
        proposal = search(terms, parents, rest, s)
        if proposal is None:
            return None
        x, duals = proposal
    else:
        x, duals = saved["multiplier"], saved["parent_dual"]
    rows = evaluate(terms, parents, rest, s, x, duals)
    if all(a < b for a, b in zip(rows, x, strict=True)):
        return dict(tilt=str(q*ratio), ratio=str(ratio), multiplier=x, parent_dual=duals,
                    row_upper=[str(a/b) for a, b in zip(rows, x, strict=True)])
    if saved is not None:
        raise ValueError("parent witness mismatch: row contraction failed")
    return None
