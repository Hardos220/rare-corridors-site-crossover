"""Search for a single H witness satisfying both exponential comparisons.

Each sum has its own clipping variables and maximum. Optionally give it
its own marginal envelope and nonnegative reach multipliers too. All
conditional prices and the four entrance multipliers stay common.
"""
import site_inner_strip as strip
import site_rim_bound as rim
from site_priced_exit import require


def propose(kernel, parents, rest, s, q, tilt, anchor, rates, groups, tables, guess, cuts, *,
            split=False, inner_five=False, paid=None):
    """Maximize common slack over the eight inequalities of Section 6.17.

    For a directly priced residual, use price * base <= peak * paid.
    This form also covers zero prices, without a large artificial slope.
    """
    import numpy as np
    from scipy.sparse import coo_matrix

    require(1 < anchor < tilt and len(kernel) == 4, "bad joint search parameters")
    if paid is not None:
        require(len(paid) == 4 and all(len(a) == len(b) and min(a) >= 0 and max(a) > 0
                                      for a, b in zip(paid, kernel, strict=True)), "bad H prices")
    names = rim.envelopes(rates, groups, True)
    # First four columns: entrance weights. Column four: common slack.
    bounds = [(.01, None)]*4+[(None, None)]

    def reserve(count, bound=(0, None)):
        begin = len(bounds)
        bounds.extend([bound]*count)
        return begin

    # The conditional comparison precedes the decomposition of J. Both
    # marginal envelopes majorize the very same function of the wiring.
    sets = [({name: reserve(5, (-2, 2)) for name in names},
             [reserve(len(law.relations)) for law in parents]) for _ in range(1+split)]
    entries, count, row_bounds = [], 0, []
    for i, (row, law, window, rem) in enumerate(zip(kernel, parents, groups, rest, strict=True)):
        for rate in (tilt, anchor):
            offset, duals = sets[int(split and rate == anchor)]
            ratio = rate/q
            terms, known, _ = rim.corner_terms(row, law, ratio, tilt, s)
            peak, price = reserve(1), reserve(len(row))
            a = count
            row_bounds.append(a)
            count += 1+2*len(row)
            scale = float((tilt/rate)**2)
            entries.extend([(a, i, -1.), (a, 4, 1.), (a, peak, scale*float(rem))])
            for k, (options, mass, slope) in enumerate(zip(terms, known, law.slopes(), strict=True)):
                b = a+1+2*k
                entries.extend([(a, price+k, scale*float(mass)), (b, price+k, -1.)])
                if paid is None:
                    entries.extend([(b+1, price+k, float(slope)), (b+1, peak, -1.)])
                else:
                    ratio_paid = paid[i][k]/law.base[k]
                    entries.extend([(b+1, price+k, 1.), (b+1, peak, -float(ratio_paid))])
                    if not ratio_paid:
                        # A margin on the signed price survives rounding up
                        # of the envelope intercept. Replay requires <= 0.
                        entries.append((b, 4, .001))
                for forms in options:
                    choice = min(forms, key=lambda form: sum(v*guess[j] for j, v in form))
                    entries.extend((b, j, float(v)) for j, v in choice)
            for k, (key, h, sites) in window.items():
                factor = ratio**h*law.base[k]
                start = offset[rim.envelope_key(key, i, k, True)]
                entries.extend((a+1+2*t, start+j, float(factor/law.base[t])) for j, t in enumerate(sites))
            for j, relation in enumerate(law.relations):
                entries.extend((a+1+2*k, duals[i]+j, float(v/law.base[k]))
                               for k, v in rim.reach_form(relation, s))

    # Each normalized wiring inequality involves exactly four weights
    # and the five coefficients of one contact, independent of the rate.
    conditions = {}
    for key, steps in rates.items():
        if inner_five:
            rows = strip.rows(key, s, tables[key])
        else:
            rows = list(zip(rim.interior(int(key[0]), s), tables[key], strict=True))
        matrix = np.zeros((len(rows), 9))
        for k, (m, prices) in enumerate(rows):
            scale = m[2]*rim.GRID if inner_five else rim.GRID
            for (j, v), charge in zip(steps, prices, strict=True):
                matrix[k, j] += float(v)*(charge/scale) if inner_five else float(v)*charge/scale
            matrix[k, 4:] = [-v/m[2] for v in m[:5]]
        conditions[key] = matrix

    def add(offset, name, number):
        nonlocal count
        entries.extend((count, j if j < 4 else offset[name]+j-4, v)
                       for j, v in enumerate(conditions[names[name]][number]) if v)
        count += 1

    for index, (offset, _) in enumerate(sets):
        for name in names:
            for number in sorted(cuts.setdefault((index, name), set())):
                add(offset, name, number)
    norm = np.zeros((1, len(bounds)))
    norm[0, :4] = 1
    objective = np.zeros(len(bounds))
    objective[4] = -1
    if split:
        # The nonbinding rows can otherwise choose different loose envelopes
        # at every pass. Minimize their costs subject to retaining the
        # current optimal slack, up to the tolerance of the proposal LP.
        cost = np.zeros(len(bounds))
        for i, j, value in entries:
            if i in row_bounds and j > 4:
                cost[j] += value
    for _ in range(20):
        ii, jj, vv = zip(*entries, strict=True)
        matrix = coo_matrix((vv, (ii, jj)), shape=(count, len(bounds))).tocsr()
        result = rim.solve(objective, matrix, np.zeros(count), bounds=bounds, A_eq=norm, b_eq=[4])
        require(result.success, "joint exterior search failed")
        if split:
            restricted = bounds.copy()
            restricted[4] = (result.x[4]-2e-7, None)
            proposal = rim.solve(cost, matrix, np.zeros(count), bounds=restricted, A_eq=norm, b_eq=[4])
            if proposal.success:
                result = proposal
        before = count
        for index, (offset, _) in enumerate(sets):
            for name, key in names.items():
                j = offset[name]
                errors = conditions[key] @ np.concatenate((result.x[:4], result.x[j:j+5]))
                active = cuts[index, name]
                for number in np.argpartition(errors, -4)[-4:]:
                    if errors[number] > 1e-7 and number not in active:
                        active.add(int(number))
                        add(offset, name, number)
        if before == count:
            break
    # Pay any omitted rows and rounding errors by raising the intercept.
    values = [round(v*rim.GRID) for v in result.x.tolist()]
    x = values[:4]
    if inner_five:
        exact = {key: strip.constraints(key, s, steps, tables[key], x) for key, steps in rates.items()}
    else:
        exact = {key: rim._constraints(key, s, steps, tables[key], x, True) for key, steps in rates.items()}
    output = [x]
    for offset, duals in sets:
        coeff = {}
        for name, start in offset.items():
            line = values[start:start+5]
            line[2] += rim._shortfall(exact[names[name]], line)
            coeff[name] = line
        dual = [[[*key, values[start+j]] for j, key in enumerate(law.relations) if values[start+j] > 0]
                for start, law in zip(duals, parents, strict=True)]
        output.extend((dual, coeff))
    return tuple(output)
